//! Zienkiewicz–Zhu stress-recovery error estimator.
//!
//! The estimator follows `../doc/CalculiX.tex` §"Zienkiewicz-Zhu error
//! estimator" (the theory; the Fortran implementation in
//! `../src/errorestimator.f` is the unrelated gradient estimator):
//!
//! 1. every element contributes its integration-point stresses;
//! 2. around every element a patch of neighbouring elements is gathered and a
//!    linear polynomial (the monomials of the linear element shape functions)
//!    is fitted to all stress samples of the patch in a least-squares sense,
//!    separately for the six stress components;
//! 3. the fitted ("smoothed") stress `s*` is evaluated at the integration
//!    points and the error is
//!
//!    ```text
//!    ||e||_e^2 = integral_e (s* - s)^T D^-1 (s* - s) dV
//!    ```
//!
//!    with `D` the isotropic elasticity matrix of the element material.  No
//!    1/2 factor is used, exactly as in the contract.
//!
//! Plane/axisymmetric handling
//! ---------------------------
//! `D^-1` is the *three-dimensional* isotropic compliance even for plane and
//! axisymmetric elements, applied to the stored six-component stress vector
//! `[xx, yy, zz, xy, xz, yz]`.  For plane stress the solver stores `zz = 0`,
//! and the 3-D compliance restricted to that subspace is exactly the plane
//! stress compliance
//! `1/E (sxx^2 + syy^2 - 2 nu sxx syy) + (1+nu)/E txy^2`.
//! For plane strain and axisymmetric elements the stored `zz` component
//! (axial/circumferential stress as produced by the solver) is used as is.
//! Plane elements are integrated over their area times the `*SOLID SECTION`
//! thickness (default 1.0), axisymmetric elements over `2 pi r` using the
//! centroid radius of each sub-triangle.
//!
//! Simplifications:
//! * the integration points get equal weights (Gauss weights are not part of
//!   `IntegrationPointResult`), the element measure comes from its corner
//!   geometry;
//! * quadratic elements (C3D10/C3D15/C3D20, CPS6/8, ...) are measured with
//!   their corner nodes only;
//! * only isotropic `*ELASTIC` data are supported.

use std::collections::BTreeSet;

use ccx_model::{ElasticType, ElementFamily, ElementResult, ElementType, Model, StepResult};

use crate::RemeshError;

/// Per-element contribution to the error estimate.
#[derive(Debug, Clone, PartialEq)]
pub struct ElementError {
    /// 0-based element index into [`Model::elements`].
    pub element: usize,
    /// Absolute error norm of the element (energy norm, or von Mises `L2`).
    pub absolute: f64,
    /// `absolute` divided by the smoothed element norm (0 when that is zero).
    pub relative: f64,
}

/// Result of [`zienkiewicz_zhu`] for one converged increment.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct ErrorEstimate {
    /// One entry per model element, in model order.  Elements that are not
    /// continuum elements get `absolute = relative = 0`.
    pub elements: Vec<ElementError>,
    /// Global error norm, `sqrt(sum_e absolute^2)`.
    pub global: f64,
    /// `global / sqrt(sum_e reference^2)`, the standard ZZ relative error.
    pub relative_global: f64,
}

/// Norm used to quantify the error.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ErrorNorm {
    /// Energy norm of the stress error, `(s* - s)^T D^-1 (s* - s)`.
    Energy,
    /// `L2` norm of the difference of the von Mises equivalent stresses.
    VonMises,
}

#[derive(Debug, Clone, Copy)]
struct IpSample {
    point: [f64; 3],
    stress: [f64; 6],
}

/// A recovered linear stress field over one patch.
#[derive(Debug, Clone, Copy)]
struct PatchFit {
    center: [f64; 3],
    scale: f64,
    /// Number of basis functions: 1 = constant, 3 = [1, x, y],
    /// 4 = [1, x, y, z] (normalised coordinates).
    nvar: usize,
    /// Coefficients per basis function and stress component.
    coeff: [[f64; 6]; 4],
}

impl PatchFit {
    fn basis(&self, p: [f64; 3]) -> [f64; 4] {
        let inv = 1.0 / self.scale;
        let mut b = [1.0, 0.0, 0.0, 0.0];
        if self.nvar >= 3 {
            b[1] = (p[0] - self.center[0]) * inv;
            b[2] = (p[1] - self.center[1]) * inv;
        }
        if self.nvar >= 4 {
            b[3] = (p[2] - self.center[2]) * inv;
        }
        b
    }

    fn eval(&self, p: [f64; 3]) -> [f64; 6] {
        let b = self.basis(p);
        let mut out = [0.0; 6];
        for (k, &bk) in b.iter().enumerate().take(self.nvar) {
            for (c, oc) in out.iter_mut().enumerate() {
                *oc += self.coeff[k][c] * bk;
            }
        }
        out
    }
}

/// Estimate the discretisation error of `model` from the stresses of the last
/// converged increment in `results`.
///
/// Only the last entry of `results` is used (a converged increment).  Every
/// continuum element of the model must have an [`ElementResult`] with at least
/// one integration point and an isotropic elastic material; non-continuum
/// elements (beams, shells, springs, ...) are reported with zero error.
pub fn zienkiewicz_zhu(
    model: &Model,
    results: &[StepResult],
    norm: ErrorNorm,
) -> Result<ErrorEstimate, RemeshError> {
    if model.elements.is_empty() {
        return Err(RemeshError::EmptyModel);
    }
    let result = results.last().ok_or(RemeshError::NoResults)?;

    // Map model element index -> result (first occurrence wins).
    let mut by_element: Vec<Option<&ElementResult>> = vec![None; model.elements.len()];
    for er in &result.elements {
        if let Some(slot) = by_element.get_mut(er.element)
            && slot.is_none()
        {
            *slot = Some(er);
        }
    }

    // Node -> incident elements, used to build the recovery patches.
    let mut node_elements: Vec<Vec<usize>> = vec![Vec::new(); model.nodes.len()];
    for (ei, e) in model.elements.iter().enumerate() {
        for &n in &e.nodes {
            if let Some(list) = node_elements.get_mut(n) {
                list.push(ei);
            }
        }
    }

    // Number of integration-point samples per element.
    let ip_counts: Vec<usize> = by_element
        .iter()
        .map(|r| r.map_or(0, |r| r.integration_points.len()))
        .collect();

    let mut errors = Vec::with_capacity(model.elements.len());
    let mut global_sq = 0.0;
    let mut reference_sq = 0.0;

    for (ei, element) in model.elements.iter().enumerate() {
        let Some(dim) = element_dimension(&element.etype) else {
            errors.push(ElementError {
                element: ei,
                absolute: 0.0,
                relative: 0.0,
            });
            continue;
        };

        let er = by_element[ei].ok_or(RemeshError::MissingElementResult {
            element: ei,
            id: element.id,
        })?;
        if er.integration_points.is_empty() {
            return Err(RemeshError::NoIntegrationPoints {
                element: ei,
                id: element.id,
            });
        }
        let (young, poisson) = elastic_parameters(model, ei)?;
        let volume = element_volume(model, ei)?;

        let samples = patch_samples(ei, dim, model, &node_elements, &by_element, &ip_counts);
        let fit = fit_patch(&samples, dim).ok_or(RemeshError::NoIntegrationPoints {
            element: ei,
            id: element.id,
        })?;

        let mut delta_sum = 0.0;
        let mut reference_sum = 0.0;
        for ip in &er.integration_points {
            let smoothed = fit.eval(ip.point);
            delta_sum += delta_measure(norm, &smoothed, &ip.stress, young, poisson);
            reference_sum += reference_measure(norm, &smoothed, young, poisson);
        }
        let n = er.integration_points.len() as f64;
        let absolute = (volume * delta_sum / n).max(0.0).sqrt();
        let reference = (volume * reference_sum / n).max(0.0).sqrt();
        let relative = if reference > 1e-30 {
            absolute / reference
        } else {
            0.0
        };

        global_sq += absolute * absolute;
        reference_sq += reference * reference;
        errors.push(ElementError {
            element: ei,
            absolute,
            relative,
        });
    }

    let global = global_sq.sqrt();
    let relative_global = if reference_sq > 1e-300 {
        global / reference_sq.sqrt()
    } else {
        0.0
    };
    Ok(ErrorEstimate {
        elements: errors,
        global,
        relative_global,
    })
}

/// Spatial dimension used for the patch polynomial: 3 for solids, 2 for plane
/// and axisymmetric elements, `None` for everything that is not a continuum.
fn element_dimension(etype: &ElementType) -> Option<usize> {
    match etype.family() {
        ElementFamily::Solid3D => Some(3),
        ElementFamily::PlaneStress | ElementFamily::PlaneStrain | ElementFamily::Axisymmetric => {
            Some(2)
        }
        _ => None,
    }
}

fn elastic_parameters(model: &Model, element: usize) -> Result<(f64, f64), RemeshError> {
    let e = &model.elements[element];
    let missing = || RemeshError::MissingMaterial { element, id: e.id };
    let section = model.section_of(element).ok_or_else(missing)?;
    let material = model
        .materials
        .get(model.sections[section].material())
        .ok_or_else(missing)?;
    let elastic = material.elastic.as_ref().ok_or_else(missing)?;
    if elastic.kind != ElasticType::Isotropic {
        return Err(RemeshError::UnsupportedMaterial { element, id: e.id });
    }
    let (young, poisson) = (elastic.young, elastic.poisson);
    if young <= 0.0
        || !young.is_finite()
        || poisson <= -1.0
        || poisson >= 0.5
        || !poisson.is_finite()
    {
        return Err(RemeshError::InvalidElastic {
            element,
            id: e.id,
            young,
            poisson,
        });
    }
    Ok((young, poisson))
}

/// Build the least-squares patch around `element`: all elements sharing a node
/// with it, expanded by one ring at a time while fewer than 4 (3 in 2-D)
/// integration-point samples are available.
fn patch_samples(
    element: usize,
    dim: usize,
    model: &Model,
    node_elements: &[Vec<usize>],
    by_element: &[Option<&ElementResult>],
    ip_counts: &[usize],
) -> Vec<IpSample> {
    let required = if dim >= 3 { 4 } else { 3 };
    let mut set: BTreeSet<usize> = BTreeSet::new();
    set.insert(element);
    for &n in &model.elements[element].nodes {
        if let Some(list) = node_elements.get(n) {
            set.extend(list.iter().copied());
        }
    }
    let mut available: usize = set.iter().map(|&ei| ip_counts[ei]).sum();

    for _ in 0..3 {
        if available >= required {
            break;
        }
        let current: Vec<usize> = set.iter().copied().collect();
        for ei in current {
            for &n in &model.elements[ei].nodes {
                if let Some(list) = node_elements.get(n) {
                    set.extend(list.iter().copied());
                }
            }
        }
        available = set.iter().map(|&ei| ip_counts[ei]).sum();
    }

    let mut samples = Vec::with_capacity(available);
    for ei in set {
        if let Some(er) = by_element[ei] {
            for ip in &er.integration_points {
                samples.push(IpSample {
                    point: ip.point,
                    stress: ip.stress,
                });
            }
        }
    }
    samples
}

/// Fit a linear stress field to `samples`, falling back to fewer monomials if
/// the normal equations are singular (e.g. all samples in one plane).
fn fit_patch(samples: &[IpSample], dim: usize) -> Option<PatchFit> {
    samples.first()?;
    let mut center = [0.0; 3];
    for s in samples {
        for k in 0..3 {
            center[k] += s.point[k];
        }
    }
    for c in &mut center {
        *c /= samples.len() as f64;
    }
    let mut scale: f64 = 0.0;
    for s in samples {
        let d2: f64 = (0..3).map(|k| (s.point[k] - center[k]).powi(2)).sum();
        scale = scale.max(d2);
    }
    let scale = if scale > 0.0 { scale.sqrt() } else { 1.0 };

    // 4 basis functions in 3-D, 3 in 2-D; fewer are tried when the samples
    // are coplanar/collinear.
    let max_var = if dim >= 3 { 4 } else { 3 };
    let minimal = 1;
    for nvar in (minimal..=max_var).rev() {
        let mut coeff = [[0.0; 6]; 4];
        let mut ok = true;
        for component in 0..6 {
            let values: Vec<f64> = samples.iter().map(|s| s.stress[component]).collect();
            let Some(c) = least_squares(samples, &values, nvar, center, scale) else {
                ok = false;
                break;
            };
            for k in 0..nvar {
                coeff[k][component] = c[k];
            }
        }
        if ok {
            return Some(PatchFit {
                center,
                scale,
                nvar,
                coeff,
            });
        }
    }
    // Constant fit is always solvable (one sample at least).
    let mut coeff = [[0.0; 6]; 4];
    for (component, cc) in coeff[0].iter_mut().enumerate() {
        let mean = samples.iter().map(|s| s.stress[component]).sum::<f64>() / samples.len() as f64;
        *cc = mean;
    }
    Some(PatchFit {
        center,
        scale,
        nvar: 1,
        coeff,
    })
}

fn least_squares(
    samples: &[IpSample],
    values: &[f64],
    nvar: usize,
    center: [f64; 3],
    scale: f64,
) -> Option<Vec<f64>> {
    let mut a = vec![vec![0.0; nvar]; nvar];
    let mut rhs = vec![0.0; nvar];
    let fit = PatchFit {
        center,
        scale,
        nvar,
        coeff: [[0.0; 6]; 4],
    };
    for (s, &v) in samples.iter().zip(values) {
        let b = fit.basis(s.point);
        for i in 0..nvar {
            rhs[i] += b[i] * v;
            for j in 0..nvar {
                a[i][j] += b[i] * b[j];
            }
        }
    }
    solve_dense(&mut a, &mut rhs)
}

/// Gaussian elimination with partial pivoting for a small dense system.
fn solve_dense(a: &mut [Vec<f64>], rhs: &mut [f64]) -> Option<Vec<f64>> {
    let n = a.len();
    if n == 0 || rhs.len() != n {
        return None;
    }
    let max_entry = a
        .iter()
        .flat_map(|row| row.iter())
        .fold(0.0_f64, |m, v| m.max(v.abs()));
    if max_entry <= 0.0 {
        return None;
    }
    let threshold = 1e-12 * max_entry;

    for col in 0..n {
        let (pivot, _) = (col..n)
            .map(|r| (r, a[r][col].abs()))
            .max_by(|x, y| x.1.total_cmp(&y.1))?;
        if a[pivot][col].abs() <= threshold {
            return None;
        }
        if pivot != col {
            a.swap(pivot, col);
            rhs.swap(pivot, col);
        }
        let diag = a[col][col];
        for row in (col + 1)..n {
            let factor = a[row][col] / diag;
            if factor == 0.0 {
                continue;
            }
            for k in col..n {
                a[row][k] -= factor * a[col][k];
            }
            rhs[row] -= factor * rhs[col];
        }
    }

    let mut x = vec![0.0; n];
    for row in (0..n).rev() {
        let mut sum = rhs[row];
        for k in (row + 1)..n {
            sum -= a[row][k] * x[k];
        }
        x[row] = sum / a[row][row];
    }
    if x.iter().all(|v| v.is_finite()) {
        Some(x)
    } else {
        None
    }
}

/// `d^T D^-1 d` for the isotropic compliance (engineering shear convention).
fn energy_density(d: &[f64; 6], young: f64, poisson: f64) -> f64 {
    let strain = [
        (d[0] - poisson * (d[1] + d[2])) / young,
        (d[1] - poisson * (d[0] + d[2])) / young,
        (d[2] - poisson * (d[0] + d[1])) / young,
        2.0 * (1.0 + poisson) * d[3] / young,
        2.0 * (1.0 + poisson) * d[4] / young,
        2.0 * (1.0 + poisson) * d[5] / young,
    ];
    d.iter().zip(strain.iter()).map(|(s, e)| s * e).sum()
}

fn von_mises(s: &[f64; 6]) -> f64 {
    let deviatoric = 0.5 * ((s[0] - s[1]).powi(2) + (s[1] - s[2]).powi(2) + (s[2] - s[0]).powi(2));
    (deviatoric + 3.0 * (s[3] * s[3] + s[4] * s[4] + s[5] * s[5]))
        .max(0.0)
        .sqrt()
}

fn delta_measure(
    norm: ErrorNorm,
    smoothed: &[f64; 6],
    raw: &[f64; 6],
    young: f64,
    poisson: f64,
) -> f64 {
    match norm {
        ErrorNorm::Energy => {
            let delta: [f64; 6] = std::array::from_fn(|i| smoothed[i] - raw[i]);
            energy_density(&delta, young, poisson)
        }
        ErrorNorm::VonMises => (von_mises(smoothed) - von_mises(raw)).powi(2),
    }
}

fn reference_measure(norm: ErrorNorm, smoothed: &[f64; 6], young: f64, poisson: f64) -> f64 {
    match norm {
        ErrorNorm::Energy => energy_density(smoothed, young, poisson),
        ErrorNorm::VonMises => von_mises(smoothed).powi(2),
    }
}

// ---------------------------------------------------------------------------
// Element geometry
// ---------------------------------------------------------------------------

/// Number of corner nodes that define the element geometry.
fn corner_count(etype: &ElementType) -> usize {
    let nodes = etype.nodes();
    match etype.family() {
        ElementFamily::Solid3D => match nodes {
            4 | 10 => 4,
            6 | 15 => 6,
            _ => 8,
        },
        ElementFamily::PlaneStress | ElementFamily::PlaneStrain | ElementFamily::Axisymmetric => {
            match nodes {
                3 | 6 => 3,
                _ => 4,
            }
        }
        _ => 0,
    }
}

/// Measure of a continuum element (volume, area times thickness, or volume of
/// revolution).  Corner nodes only, see the module documentation.
pub fn element_volume(model: &Model, element: usize) -> Result<f64, RemeshError> {
    let e = &model.elements[element];
    let corners = corner_count(&e.etype);
    if corners == 0 || e.nodes.len() < corners {
        return Err(RemeshError::UnsupportedElement {
            element,
            id: e.id,
            etype: e.etype.name().to_string(),
        });
    }
    let coords: Vec<[f64; 3]> = e.nodes[..corners]
        .iter()
        .map(|&n| model.nodes[n].x)
        .collect();

    let volume = match e.etype.family() {
        ElementFamily::Solid3D => solid_volume(&coords),
        ElementFamily::PlaneStress | ElementFamily::PlaneStrain => {
            planar_area(&coords) * thickness(model, element)
        }
        ElementFamily::Axisymmetric => 2.0 * std::f64::consts::PI * planar_first_moment(&coords),
        _ => 0.0,
    };

    if !volume.is_finite() || volume <= 0.0 {
        return Err(RemeshError::DegenerateElement {
            element,
            id: e.id,
            volume,
        });
    }
    Ok(volume)
}

fn thickness(model: &Model, element: usize) -> f64 {
    model
        .section_of(element)
        .and_then(|s| match &model.sections[s] {
            ccx_model::Section::Solid { thickness, .. } => *thickness,
            _ => None,
        })
        .unwrap_or(1.0)
}

pub(crate) fn tet_volume(a: [f64; 3], b: [f64; 3], c: [f64; 3], d: [f64; 3]) -> f64 {
    let u = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
    let v = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
    let w = [d[0] - a[0], d[1] - a[1], d[2] - a[2]];
    let det = u[0] * (v[1] * w[2] - v[2] * w[1]) - u[1] * (v[0] * w[2] - v[2] * w[0])
        + u[2] * (v[0] * w[1] - v[1] * w[0]);
    det / 6.0
}

/// Signed volume via the six-tetrahedron split around the `0-6` body diagonal
/// (the standard partition of a hexahedron; all six tets are positively
/// oriented for the CalculiX C3D8 node order).
pub(crate) fn hex_volume(coords: &[[f64; 3]]) -> f64 {
    const SPLIT: [[usize; 4]; 6] = [
        [0, 1, 2, 6],
        [0, 2, 3, 6],
        [0, 3, 7, 6],
        [0, 7, 4, 6],
        [0, 4, 5, 6],
        [0, 6, 5, 1],
    ];
    SPLIT
        .iter()
        .map(|t| tet_volume(coords[t[0]], coords[t[1]], coords[t[2]], coords[t[3]]))
        .sum()
}

fn solid_volume(coords: &[[f64; 3]]) -> f64 {
    match coords.len() {
        4 => tet_volume(coords[0], coords[1], coords[2], coords[3]),
        6 => {
            // Wedge 0,1,2 (bottom) / 3,4,5 (top).
            tet_volume(coords[0], coords[1], coords[2], coords[3])
                + tet_volume(coords[1], coords[2], coords[3], coords[4])
                + tet_volume(coords[2], coords[3], coords[4], coords[5])
        }
        8 => hex_volume(coords),
        _ => 0.0,
    }
}

fn tri_area(a: [f64; 3], b: [f64; 3], c: [f64; 3]) -> f64 {
    0.5 * ((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])).abs()
}

fn planar_area(coords: &[[f64; 3]]) -> f64 {
    match coords.len() {
        3 => tri_area(coords[0], coords[1], coords[2]),
        4 => tri_area(coords[0], coords[1], coords[2]) + tri_area(coords[0], coords[2], coords[3]),
        _ => 0.0,
    }
}

fn tri_first_moment(a: [f64; 3], b: [f64; 3], c: [f64; 3]) -> f64 {
    tri_area(a, b, c) * (a[0] + b[0] + c[0]) / 3.0
}

fn planar_first_moment(coords: &[[f64; 3]]) -> f64 {
    match coords.len() {
        3 => tri_first_moment(coords[0], coords[1], coords[2]),
        4 => {
            tri_first_moment(coords[0], coords[1], coords[2])
                + tri_first_moment(coords[0], coords[2], coords[3])
        }
        _ => 0.0,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn cube() -> Vec<[f64; 3]> {
        vec![
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 1.0],
            [1.0, 1.0, 1.0],
            [0.0, 1.0, 1.0],
        ]
    }

    #[test]
    fn hex_and_tet_volumes_are_exact_for_the_unit_cube() {
        assert!((hex_volume(&cube()) - 1.0).abs() < 1e-15);
        assert!((tet_volume(cube()[0], cube()[1], cube()[2], cube()[6]) - 1.0 / 6.0).abs() < 1e-16);
    }

    #[test]
    fn isotropic_energy_density_matches_the_compliance() {
        // Uniaxial stress: sigma^T D^-1 sigma = sigma^2 / E.
        let s = [2.0, 0.0, 0.0, 0.0, 0.0, 0.0];
        assert!((energy_density(&s, 4.0, 0.25) - 1.0).abs() < 1e-14);
        // Pure shear: tau^2 / mu with mu = E / (2 (1 + nu)).
        let s = [0.0, 0.0, 0.0, 3.0, 0.0, 0.0];
        let mu = 4.0 / (2.0 * 1.25);
        assert!((energy_density(&s, 4.0, 0.25) - 9.0 / mu).abs() < 1e-13);
    }

    #[test]
    fn von_mises_of_uniaxial_stress_is_the_stress() {
        assert!((von_mises(&[5.0, 0.0, 0.0, 0.0, 0.0, 0.0]) - 5.0).abs() < 1e-14);
        assert_eq!(von_mises(&[0.0; 6]), 0.0);
    }

    #[test]
    fn the_patch_fit_reproduces_a_linear_field_exactly() {
        let samples: Vec<IpSample> = [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [0.5, 0.5, 0.5],
            [1.0, 1.0, 1.0],
        ]
        .into_iter()
        .map(|point| IpSample {
            point,
            stress: [1.0 + 2.0 * point[0] - point[1] + 3.0 * point[2]; 6],
        })
        .collect();
        let fit = fit_patch(&samples, 3).unwrap();
        for sample in &samples {
            let value = fit.eval(sample.point);
            assert!((value[0] - sample.stress[0]).abs() < 1e-12);
        }
    }

    #[test]
    fn dense_solver_rejects_a_singular_matrix() {
        let mut a = vec![vec![1.0, 2.0], vec![2.0, 4.0]];
        let mut rhs = vec![1.0, 2.0];
        assert!(solve_dense(&mut a, &mut rhs).is_none());
        let mut a = vec![vec![2.0, 0.0], vec![0.0, 3.0]];
        let mut rhs = vec![4.0, 9.0];
        let x = solve_dense(&mut a, &mut rhs).unwrap();
        assert!((x[0] - 2.0).abs() < 1e-14);
        assert!((x[1] - 3.0).abs() < 1e-14);
    }
}
