//! Beam section forces for `*EL FILE, SECTION FORCES` + `OUTPUT=2D`.
//!
//! CalculiX writes the original 1-D mesh with this request and replaces the
//! nodal stress tensor by the six section resultants of `map3dto1d2d.f`
//! lines 313-490:
//!
//! ```text
//! y1 = F·e1      y2 = F·e2      y3 = F·e3
//! y4 = M·e3      y5 = M·e2      y6 = M·e1
//! ```
//!
//! where `F = ∫ σ·n dA` and `M = ∫ r × F` over the section, `e3` is the beam
//! axis and `e1/e2` the local section axes.  The FRD components are
//! `SXX..SZX = y1..y6` (verified against `simplebeam.frd.ref` and
//! `boxprofile2.frd.ref`).
//!
//! The port's equivalent beam already stores the expanded solid's stress at
//! the full print scheme ([`ccx_beam::section_scheme`]), so the integral is
//! evaluated directly on those points and extrapolated linearly along the
//! beam axis to the source nodes, reproducing the two/three station layout of
//! `map3dto1d2d.f`.

use ccx_beam::{BeamSectionProps, section_scheme};
use ccx_model::{BeamShape, ElementFamily, ElementType, Material, Model, Section, StepResult};

fn beam_props(model: &Model, element: usize) -> Option<BeamSectionProps> {
    let section = model
        .section_of(element)
        .map(|index| &model.sections[index])?;
    let Section::Beam {
        thickness,
        shape,
        general_props,
        ..
    } = section
    else {
        return None;
    };
    Some(match shape {
        Some(BeamShape::Rectangular { width, height }) => {
            BeamSectionProps::rectangular(*width, *height)
        }
        Some(BeamShape::Circular { radius }) => {
            let (d1, d2) = (thickness[0], thickness[1]);
            if d1.is_finite() && d2.is_finite() && d1 > 0.0 && d2 > 0.0 {
                BeamSectionProps::elliptical(d1, d2)
            } else {
                BeamSectionProps::circular(*radius)
            }
        }
        Some(BeamShape::Pipe { outer, inner }) => BeamSectionProps::pipe(*outer, *inner),
        Some(BeamShape::Box { width, height, t }) => {
            BeamSectionProps::box_section(*width, *height, *t)
        }
        Some(BeamShape::General {
            area,
            i11,
            i12,
            i22,
            j,
        }) => {
            let k = general_props
                .as_ref()
                .and_then(|values| values.get(4).copied())
                .unwrap_or(*j);
            ccx_beam::BeamSectionProps {
                area: *area,
                i11: *i11,
                i22: *i22,
                i12: *i12,
                j: i11 + i22,
                shear_k1: if k.is_finite() && k > 0.0 {
                    k
                } else {
                    5.0 / 6.0
                },
                shear_k2: if k.is_finite() && k > 0.0 {
                    k
                } else {
                    5.0 / 6.0
                },
                geometry: ccx_beam::BeamGeometry::Derived,
            }
        }
        None => {
            let t = [thickness[0], thickness[1]];
            if t[0].is_finite() && t[0] > 0.0 && t[1].is_finite() && t[1] > 0.0 {
                BeamSectionProps::from_thickness(t)
            } else {
                return None;
            }
        }
    })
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

/// Section resultants of one beam element, one `[SXX,SYY,SZZ,SXY,SYZ,SZX]`
/// row per source node.
fn element_section_forces(
    model: &Model,
    element: usize,
    result: &ccx_model::ElementResult,
) -> Option<Vec<[f64; 6]>> {
    let data = &model.elements[element];
    let props = beam_props(model, element)?;
    let scheme = section_scheme(&data.etype, &props).ok()?;
    if scheme.len() != result.integration_points.len() {
        return None;
    }

    let coords: Vec<[f64; 3]> = data.nodes.iter().map(|&node| model.nodes[node].x).collect();
    let material = Material::default();
    let section = model
        .section_of(element)
        .map(|index| &model.sections[index]);
    let axis1 = match section {
        Some(Section::Beam { normal, .. }) => *normal,
        _ => None,
    };
    let ctx = ccx_beam::BeamContext {
        etype: data.etype.clone(),
        coords: &coords,
        props: &props,
        material: &material,
        axis1,
        axis2: None,
    };
    let axes = ccx_beam::local_axes(&ctx).ok()?;
    let (e1, e2, e3) = (axes[0], axes[1], axes[2]);

    // Group the print scheme by axial station and accumulate the six
    // resultants in the section frame.
    let mut stations: Vec<(f64, [f64; 6])> = Vec::new();
    for (point, scheme_point) in result.integration_points.iter().zip(&scheme) {
        let stress = point.stress;
        let traction = [
            stress[0] * e3[0] + stress[3] * e3[1] + stress[4] * e3[2],
            stress[3] * e3[0] + stress[1] * e3[1] + stress[5] * e3[2],
            stress[4] * e3[0] + stress[5] * e3[1] + stress[2] * e3[2],
        ];
        let r = [
            e1[0] * scheme_point.offset[0] + e2[0] * scheme_point.offset[1],
            e1[1] * scheme_point.offset[0] + e2[1] * scheme_point.offset[1],
            e1[2] * scheme_point.offset[0] + e2[2] * scheme_point.offset[1],
        ];
        let force = [
            traction[0] * scheme_point.weight,
            traction[1] * scheme_point.weight,
            traction[2] * scheme_point.weight,
        ];
        let moment = cross(r, force);
        let values = [
            dot(force, e1),
            dot(force, e2),
            dot(force, e3),
            dot(moment, e3),
            dot(moment, e2),
            dot(moment, e1),
        ];
        let xi = scheme_point.axial;
        if let Some((_, sum)) = stations
            .iter_mut()
            .find(|(station, _)| (*station - xi).abs() <= 1.0e-10)
        {
            for (slot, value) in sum.iter_mut().zip(values) {
                *slot += value;
            }
        } else {
            stations.push((xi, values));
        }
    }
    stations.sort_by(|a, b| a.0.total_cmp(&b.0));
    if stations.is_empty() {
        return None;
    }

    // Linear interpolation/extrapolation along the beam axis.  One station is
    // constant (`B31R`); two or three reproduce the quadratic source nodes.
    let nnode = data.nodes.len();
    let nodes = if nnode >= 3 {
        vec![-1.0, 0.0, 1.0]
    } else {
        vec![-1.0, 1.0]
    };
    let mut out = Vec::with_capacity(nnode);
    for &node in &nodes {
        let mut values = [0.0; 6];
        if stations.len() == 1 {
            values = stations[0].1;
        } else {
            let sxx: f64 = stations.iter().map(|(xi, _)| *xi).sum();
            let sxx2: f64 = stations.iter().map(|(xi, _)| xi * xi).sum();
            let n = stations.len() as f64;
            let denominator = n * sxx2 - sxx * sxx;
            for (component, slot) in values.iter_mut().enumerate() {
                let sy: f64 = stations.iter().map(|(_, v)| v[component]).sum();
                let sxy: f64 = stations.iter().map(|(xi, v)| xi * v[component]).sum();
                let slope = if denominator.abs() > 1.0e-30 {
                    (n * sxy - sxx * sy) / denominator
                } else {
                    0.0
                };
                let intercept = (sy - slope * sxx) / n;
                *slot = intercept + slope * node;
            }
        }
        out.push(values);
    }
    Some(out)
}

/// Nodal section forces (`SXX..SZX`) for a compact 2-D beam FRD.
///
/// Nodes shared by several beam elements receive the arithmetic mean of the
/// per-element resultants (the section force is continuous at a shared node).
pub fn nodal_section_forces(model: &Model, result: &StepResult) -> Vec<[f64; 6]> {
    let mut sums = vec![[0.0; 6]; model.nodes.len()];
    let mut counts = vec![0usize; model.nodes.len()];
    for element_result in &result.elements {
        let Some(element) = model.elements.get(element_result.element) else {
            continue;
        };
        if element.etype.family() != ElementFamily::Beam
            || matches!(element.etype, ElementType::Unsupported(_))
        {
            continue;
        }
        let Some(values) = element_section_forces(model, element_result.element, element_result)
        else {
            continue;
        };
        for (local, &node) in element.nodes.iter().enumerate() {
            let Some(value) = values.get(local) else {
                continue;
            };
            let Some(slot) = sums.get_mut(node) else {
                continue;
            };
            for (sum, value) in slot.iter_mut().zip(value) {
                *sum += value;
            }
            counts[node] += 1;
        }
    }
    sums.iter()
        .zip(counts)
        .map(|(sum, count)| {
            if count == 0 {
                [0.0; 6]
            } else {
                sum.map(|value| value / count as f64)
            }
        })
        .collect()
}
