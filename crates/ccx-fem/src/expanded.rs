//! Expanded 1-D/2-D solids (`lakon(7:7)='L'`).
//!
//! CalculiX never assembles a membrane or shell from a separate shell
//! formulation.  `../src/gen3delem.f:352-376` rewrites the source element to
//! a volume element with the `L` marker in column 7 of the 8-character
//! `lakon` label:
//!
//! ```text
//! M3D3/S3  -> C3D6  L
//! M3D4     -> C3D8  L
//! M3D4R/S4R-> C3D8R L
//! S4       -> C3D8I L
//! M3D6/S6  -> C3D15 L
//! M3D8     -> C3D20 L
//! M3D8R/S8R-> C3D20RL
//! ```
//!
//! **There is no `L` branch in `e_c3d.f`.**  This was verified against the
//! tree in `../src` (2021 source, 2402 lines) and against the upstream
//! CalculiX 2.23 source (2012 lines): the only `lakon(7:7)` tests in
//! `e_c3d.f` are `'A'`, `'S'`, `'E'`, `'C'` and the composite `'LC'`.
//! The `L` marker is consumed by the *expansion* routines
//! (`gen3dnor.f`, `gen3dboun.f`, `gen3dforc.f`, `gen3dmembrane.f`) to build
//! the three through-thickness nodes and the hinge MPCs.  The element
//! stiffness and results are exactly those of the generic `C3D6/C3D8/C3D15/
//! C3D20` routine, i.e. [`crate::element_stiffness`] and
//! [`crate::element_results`] with the expanded node coordinates.
//!
//! Consequently [`l_stiffness`]/[`l_stiffness_into`] are byte-for-byte
//! identical to the native solid path for `C3D6/C3D8/C3D8R/C3D15/C3D20`
//! **shell** contexts, and [`l_results`] is identical for shell contexts.  Two exceptions are
//! deliberate: `C3D20R` shell layers receive the orthogonal expansion-layer
//! hourglass control of [`crate::c3d20r_hourglass_into`], and
//! [`ExpandedKind::Membrane`] uses the condensed mid-surface membrane of
//! [`crate::membrane`].  The **native** path is untouched and stays
//! bit-identical (the golden regression pins it).
//!
//! The additive descriptor lets solver/expansion call sites record the source
//! of an element without changing `ccx-model`; the descriptor is validated
//! here and carries the physical thickness and `*NORMAL` vectors used by
//! [`l_results_in_user_axes`].
//!
//! # Membranes
//!
//! CalculiX suppresses the bending response of an expanded membrane with the
//! hinge MPC `u(bottom)+u(top)=2·u(reference)` of
//! `../src/gen3dmembrane.f:35-90` (generated for every source node by
//! `../src/gen3dnor.f:424`).  With [`ExpandedKind::Membrane`] and a
//! `C3D6/C3D8/C3D8R` element, [`l_stiffness`]/[`l_results`] therefore use the
//! **condensed mid-surface membrane** of [`crate::membrane`]: only
//! `u_mid=(u_bottom+u_top)/2` carries plane-stress membrane energy; the
//! relative layer (bending) and transverse mid-surface modes are the
//! geometric-stiffness-only membrane mechanism, exactly as in CalculiX.
//!
//! The native-solid result for the same expanded 32-node `membrane1` mesh
//! with all outer layer nodes fixed, `-7.42502e-6`, is reproduced by the
//! native path.  The reference `-5.327e-3` is the geometrically nonlinear
//! membrane solution; the port's nonlinear tangent is assembled directly in
//! `ccx-solver/src/nonlinear.rs` (`NonlinearSystem::assemble/tangent`) and
//! does not call `ccx-fem::element_stiffness` yet.  That call site is the
//! remaining solver/expansion hook, documented in the report.

use crate::{ElementContext, FemError, element_results, element_stiffness_into};
use ccx_model::ElementType;

/// Kind of 2-D source element that produced an expanded solid.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ExpandedKind {
    /// `M3D3/M3D4/M3D4R/M3D6/M3D8/M3D8R` (`*MEMBRANE SECTION`).
    Membrane,
    /// Monolithic `S3/S4/S4R/S6/S8/S8R` (`*SHELL SECTION`), source-faithful
    /// generic solid; no C3D20R hourglass is added.
    Shell,
    /// Layered/composite shell (`*SHELL SECTION, COMPOSITE`), where one
    /// `C3D20R` brick per layer is thin enough to expose the reduced-rule
    /// hourglass modes.  Opt-in: monolithic shells keep [`Self::Shell`] so
    /// rotation-sensitive decks (`shell7rot`) are not over-stiffened.
    LayeredShell,
}

impl ExpandedKind {
    /// The CalculiX column-7 marker (`'L'` for both kinds).
    #[must_use]
    pub fn lakon_marker(self) -> char {
        'L'
    }
}

/// Additive description of an expanded solid.
///
/// This does not change the stiffness/results (the `L` marker has no
/// `e_c3d.f` branch).  It validates the expansion data and gives callers a
/// place to carry the physical section thickness and the source-surface
/// normals, which are needed by shell output/recovery code.
#[derive(Debug, Clone, Copy)]
pub struct ExpandedContext<'a> {
    /// Membrane or shell source family.
    pub kind: ExpandedKind,
    /// Physical section thickness (`*MEMBRANE SECTION`/`*SHELL SECTION`).
    pub thickness: f64,
    /// Optional per-source-node through-thickness normal, in CalculiX node
    /// order (`src/norshell*.f`, `*NORMAL`).  For an `M3D4` -> `C3D8 L`
    /// expansion this has four entries; for `M3D8` -> `C3D20 L` it has
    /// eight.
    pub normals: Option<&'a [[f64; 3]]>,
    /// Optional per-source-node thickness (`*NODAL THICKNESS`).
    pub nodal_thickness: Option<&'a [f64]>,
}

impl<'a> ExpandedContext<'a> {
    /// A constant-thickness expansion without normals.
    #[must_use]
    pub fn new(kind: ExpandedKind, thickness: f64) -> Self {
        Self {
            kind,
            thickness,
            normals: None,
            nodal_thickness: None,
        }
    }

    /// Validate the descriptor against the element type.
    ///
    /// # Errors
    /// Returns [`FemError::Unsupported`] when `etype` is not one of the
    /// volume families produced by `gen3delem.f`, or
    /// [`FemError::InvalidThickness`] for a non-positive thickness.
    pub fn validate(self, etype: &ElementType) -> Result<(), FemError> {
        if !is_expanded_volume(etype) {
            return Err(FemError::Unsupported(etype.clone()));
        }
        if !(self.thickness.is_finite() && self.thickness > 0.0) {
            return Err(FemError::InvalidThickness {
                thickness: self.thickness,
            });
        }
        let Some(expected) = expanded_source_nodes(etype) else {
            return Err(FemError::Unsupported(etype.clone()));
        };
        if let Some(normals) = self.normals {
            if normals.len() != expected {
                return Err(FemError::Degenerate(format!(
                    "expanded {etype:?} expects {expected} source normals, got {}",
                    normals.len()
                )));
            }
            for n in normals {
                let d = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
                if !d.is_finite() || d <= 1.0e-12 {
                    return Err(FemError::Degenerate(
                        "expanded through-thickness normal has zero length".into(),
                    ));
                }
            }
        }
        if let Some(t) = self.nodal_thickness {
            if t.len() != expected {
                return Err(FemError::Degenerate(format!(
                    "expanded {etype:?} expects {expected} nodal thicknesses, got {}",
                    t.len()
                )));
            }
            if let Some(bad) = t.iter().copied().find(|v| !v.is_finite() || *v <= 0.0) {
                return Err(FemError::InvalidThickness { thickness: bad });
            }
        }
        Ok(())
    }
}

/// Number of source 2-D nodes whose layer pair forms an expanded solid.
///
/// `gen3dfrom2d.f` duplicates each source node into two layer nodes and, for
/// the quadratic families, inserts unused middle nodes.  This helper returns
/// the count of *source* nodes (`3, 4, 6, 8`), which is the expected length
/// of [`ExpandedContext::normals`] and [`ExpandedContext::nodal_thickness`].
#[must_use]
pub fn expanded_source_nodes(etype: &ElementType) -> Option<usize> {
    use ElementType::*;
    match etype {
        C3D6 | C3D8 | C3D8R | C3D8I => Some(match etype {
            C3D6 => 3,
            _ => 4,
        }),
        C3D15 | C3D20 | C3D20R => Some(if matches!(etype, C3D15) { 6 } else { 8 }),
        _ => None,
    }
}

/// `true` for the solid families produced by `gen3delem.f` from 2-D input.
#[must_use]
pub fn is_expanded_volume(etype: &ElementType) -> bool {
    matches!(
        etype,
        ElementType::C3D6
            | ElementType::C3D8
            | ElementType::C3D8R
            | ElementType::C3D8I
            | ElementType::C3D15
            | ElementType::C3D20
            | ElementType::C3D20R
    )
}

/// Stiffness of an expanded `L` solid.
///
/// `e_c3d.f` has no `L` branch, so the generic solid is used.  The lone
/// element-level exception is `C3D20R`: the 2x2x2 rule leaves six spurious
/// modes and a thin composite layer can expose them, so the `L` path adds
/// [`crate::c3d20r_hourglass_into`].  `expanded` is validated first.
///
/// # Errors
/// Propagates [`ExpandedContext::validate`] and the native element errors.
pub fn l_stiffness(
    ctx: &ElementContext<'_>,
    expanded: &ExpandedContext<'_>,
) -> Result<Vec<f64>, FemError> {
    let mut out = Vec::new();
    l_stiffness_into(ctx, expanded, &mut out)?;
    Ok(out)
}

/// Scratch-buffer variant of [`l_stiffness`].
///
/// For [`ExpandedKind::LayeredShell`] `C3D20R` the reduced 2x2x2 rule leaves
/// six spurious modes beyond the rigid-body space; this path adds the
/// orthogonal layer hourglass control [`crate::c3d20r_hourglass_into`].  Monolithic
/// [`ExpandedKind::Shell`] and the native `element_stiffness` path are
/// unchanged and stay bit-identical.
///
/// # Errors
/// Propagates [`ExpandedContext::validate`] and the native element errors.
pub fn l_stiffness_into(
    ctx: &ElementContext<'_>,
    expanded: &ExpandedContext<'_>,
    out: &mut Vec<f64>,
) -> Result<(), FemError> {
    expanded.validate(&ctx.etype)?;
    if expanded.kind == ExpandedKind::Membrane && crate::membrane::is_expanded_membrane(&ctx.etype)
    {
        let k = crate::membrane::membrane_stiffness(ctx, expanded)?;
        out.clear();
        out.extend_from_slice(&k);
        return Ok(());
    }
    element_stiffness_into(ctx, out)?;
    if expanded.kind == ExpandedKind::LayeredShell && matches!(ctx.etype, ElementType::C3D20R) {
        crate::c3d20r_hourglass_into(ctx, out)?;
    }
    Ok(())
}

/// Results of an expanded `L` solid.
///
/// Source-faithful: identical to [`element_results`] because the expanded
/// `C3D*` element is the generic solid; the `L` marker only affects the
/// expansion/constraint routines.
///
/// # Errors
/// Propagates [`ExpandedContext::validate`] and the native element errors.
pub fn l_results(
    ctx: &ElementContext<'_>,
    expanded: &ExpandedContext<'_>,
    u_local: &[f64],
) -> Result<Vec<ccx_model::IntegrationPointResult>, FemError> {
    expanded.validate(&ctx.etype)?;
    if expanded.kind == ExpandedKind::Membrane && crate::membrane::is_expanded_membrane(&ctx.etype)
    {
        return crate::membrane::membrane_results(ctx, expanded, u_local);
    }
    element_results(ctx, u_local)
}

/// Local Cartesian frame built from a `*NORMAL` through-thickness vector.
///
/// `e3` is the normalized user normal; `e1` is the projection of the global
/// x-axis on the plane (global z when the angle to the normal is below 0.1°,
/// as `../src/normals.f` and `doc/CalculiX.tex` prescribe); `e2 = e3 × e1`.
///
/// # Errors
/// Returns [`FemError::Degenerate`] for a zero normal.
pub fn local_axes_from_normal(normal: [f64; 3]) -> Result<[[f64; 3]; 3], FemError> {
    let len = (normal[0] * normal[0] + normal[1] * normal[1] + normal[2] * normal[2]).sqrt();
    if !len.is_finite() || len <= 1.0e-14 {
        return Err(FemError::Degenerate(
            "user through-thickness normal has zero length".into(),
        ));
    }
    let e3 = [normal[0] / len, normal[1] / len, normal[2] / len];
    let project = |axis: [f64; 3]| {
        let d = axis[0] * e3[0] + axis[1] * e3[1] + axis[2] * e3[2];
        [
            axis[0] - d * e3[0],
            axis[1] - d * e3[1],
            axis[2] - d * e3[2],
        ]
    };
    let mut e1 = project([1.0, 0.0, 0.0]);
    let mut n1 = (e1[0] * e1[0] + e1[1] * e1[1] + e1[2] * e1[2]).sqrt();
    if n1 < 1.0e-3 {
        e1 = project([0.0, 0.0, 1.0]);
        n1 = (e1[0] * e1[0] + e1[1] * e1[1] + e1[2] * e1[2]).sqrt();
    }
    if n1 <= 1.0e-14 {
        return Err(FemError::Degenerate(
            "cannot build a tangent plane for the user normal".into(),
        ));
    }
    e1 = [e1[0] / n1, e1[1] / n1, e1[2] / n1];
    let e2 = [
        e3[1] * e1[2] - e3[2] * e1[1],
        e3[2] * e1[0] - e3[0] * e1[2],
        e3[0] * e1[1] - e3[1] * e1[0],
    ];
    Ok([e1, e2, e3])
}

impl ExpandedContext<'_> {
    /// Mean of the supplied source-node normals, if any.
    #[must_use]
    pub fn mean_normal(&self) -> Option<[f64; 3]> {
        let normals = self.normals?;
        if normals.is_empty() {
            return None;
        }
        let mut sum = [0.0; 3];
        for n in normals {
            sum[0] += n[0];
            sum[1] += n[1];
            sum[2] += n[2];
        }
        let len = (sum[0] * sum[0] + sum[1] * sum[1] + sum[2] * sum[2]).sqrt();
        if !len.is_finite() || len <= 1.0e-14 {
            return None;
        }
        Some([sum[0] / len, sum[1] / len, sum[2] / len])
    }
}

/// Rotate a stress/strain-like symmetric tensor to local axes.
///
/// `t` is `[xx, yy, zz, xy, xz, yz]`; `engineering_shear` must be `true` for
/// strain (the input/output shear components are `gamma = 2 e`) and `false`
/// for stress.  `axes` is the frame returned by [`local_axes_from_normal`].
#[must_use]
pub fn tensor_to_local(t: [f64; 6], axes: &[[f64; 3]; 3], engineering_shear: bool) -> [f64; 6] {
    let factor = if engineering_shear { 0.5 } else { 1.0 };
    let g = [
        [t[0], t[3] * factor, t[4] * factor],
        [t[3] * factor, t[1], t[5] * factor],
        [t[4] * factor, t[5] * factor, t[2]],
    ];
    let mut out = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            let mut s = 0.0;
            for a in 0..3 {
                for b in 0..3 {
                    s += axes[i][a] * g[a][b] * axes[j][b];
                }
            }
            out[i][j] = s;
        }
    }
    let scale = if engineering_shear { 2.0 } else { 1.0 };
    [
        out[0][0],
        out[1][1],
        out[2][2],
        out[0][1] * scale,
        out[0][2] * scale,
        out[1][2] * scale,
    ]
}

/// Rotate a local symmetric tensor back to the global axes.
///
/// This is the inverse of [`tensor_to_local`] for an orthonormal `axes`.
#[must_use]
pub fn tensor_from_local(t: [f64; 6], axes: &[[f64; 3]; 3], engineering_shear: bool) -> [f64; 6] {
    let factor = if engineering_shear { 0.5 } else { 1.0 };
    let l = [
        [t[0], t[3] * factor, t[4] * factor],
        [t[3] * factor, t[1], t[5] * factor],
        [t[4] * factor, t[5] * factor, t[2]],
    ];
    let mut out = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            let mut s = 0.0;
            for a in 0..3 {
                for b in 0..3 {
                    s += axes[a][i] * l[a][b] * axes[b][j];
                }
            }
            out[i][j] = s;
        }
    }
    let scale = if engineering_shear { 2.0 } else { 1.0 };
    [
        out[0][0],
        out[1][1],
        out[2][2],
        out[0][1] * scale,
        out[0][2] * scale,
        out[1][2] * scale,
    ]
}
/// [`l_results`] in the local frame of the `*NORMAL` vectors.
///
/// The result points and energies are unchanged; stress and strain are
/// rotated from global to the local shell axes.  Without user normals this
/// is exactly [`l_results`].
///
/// # Errors
/// Propagates [`l_results`] and [`local_axes_from_normal`].
pub fn l_results_in_user_axes(
    ctx: &ElementContext<'_>,
    expanded: &ExpandedContext<'_>,
    u_local: &[f64],
) -> Result<Vec<ccx_model::IntegrationPointResult>, FemError> {
    let mut points = l_results(ctx, expanded, u_local)?;
    let Some(normal) = expanded.mean_normal() else {
        return Ok(points);
    };
    let axes = local_axes_from_normal(normal)?;
    for point in &mut points {
        point.stress = tensor_to_local(point.stress, &axes, false);
        point.strain = tensor_to_local(point.strain, &axes, true);
    }
    Ok(points)
}

/// Spatial dimension of the source 2-D element (`C3D6/C3D8` -> 2).
#[must_use]
pub fn source_dimension(etype: &ElementType) -> Option<usize> {
    expanded_source_nodes(etype).map(|_| 2)
}

#[cfg(test)]
mod tests {
    use super::*;
    use ccx_model::{Elastic, Material};

    fn material() -> Material {
        Material {
            name: "STEEL".into(),
            elastic: Some(Elastic {
                kind: ccx_model::ElasticType::Isotropic,
                young: 210_000.0,
                poisson: 0.3,
                table: Vec::new(),
            }),
            ..Material::default()
        }
    }

    #[test]
    fn source_node_counts() {
        assert_eq!(expanded_source_nodes(&ElementType::C3D6), Some(3));
        assert_eq!(expanded_source_nodes(&ElementType::C3D8), Some(4));
        assert_eq!(expanded_source_nodes(&ElementType::C3D8R), Some(4));
        assert_eq!(expanded_source_nodes(&ElementType::C3D15), Some(6));
        assert_eq!(expanded_source_nodes(&ElementType::C3D20), Some(8));
        assert_eq!(expanded_source_nodes(&ElementType::C3D20R), Some(8));
        assert_eq!(expanded_source_nodes(&ElementType::CPS4), None);
        assert!(is_expanded_volume(&ElementType::C3D8));
        assert!(!is_expanded_volume(&ElementType::CPS4));
    }

    #[test]
    fn validation_rejects_bad_thickness() {
        let m = material();
        let coords = vec![[0.0; 3]; 8];
        let ctx = ElementContext {
            etype: ElementType::C3D8,
            coords: &coords,
            material: &m,
            thickness: 1.0,
            orientation: None,
        };
        let bad = ExpandedContext::new(ExpandedKind::Membrane, 0.0);
        assert!(matches!(
            l_stiffness(&ctx, &bad),
            Err(FemError::InvalidThickness { .. })
        ));
        let wrong = ExpandedContext::new(ExpandedKind::Membrane, 1.0);
        let ctx2 = ElementContext {
            etype: ElementType::CPS4,
            coords: &[],
            material: &m,
            thickness: 1.0,
            orientation: None,
        };
        assert!(matches!(
            l_stiffness(&ctx2, &wrong),
            Err(FemError::Unsupported(_))
        ));
    }
}
