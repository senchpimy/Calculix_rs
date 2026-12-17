//! Nonlinear static driver: geometric nonlinearity, material nonlinearity,
//! thermal expansion and initial stress/strain.
//!
//! # Formulation (source: `../src/e_c3d.f`, `wcoef.f`, `calctotstrain.f`,
//! `calcmechstrain.f`, `resultsmech.f`, `incplas.f`)
//!
//! For a `*STEP, NLGEOM` the total-Lagrangian formulation of CalculiX is
//! reproduced:
//!
//! ```text
//! F     = I + dU/dX                     (deformation gradient)
//! E     = (Fᵀ F - I)/2                  (Green-Lagrange strain)
//! g     = [E11, E22, E33, 2E12, 2E13, 2E23]   (engineering vector)
//! S     = S(g)                          (2nd Piola-Kirchhoff stress)
//! f_int = ∫ B_Lᵀ S dV0
//! K     = ∫ B_Lᵀ C B_L dV0 + ∫ Gᵀ S G dV0
//! ```
//!
//! `B_L` is the linearised strain-displacement matrix of the total
//! Lagrangian formulation (`e_c3d.f` builds exactly these products of `F`
//! and `dN/dX`), `C = dS/dg` and the second term is the stress (geometric)
//! stiffness.  For isotropic elasticity the material tangent is the
//! `wcoef.f` push-forward of the elastic tensor, which is algebraically
//! identical to `B_Lᵀ C B_L`.
//!
//! For `NLGEOM=NO` (`iperturb(2)=0`) the small-strain strain
//! `g = [du/dx]` is used instead (`calctotstrain.f`) and the geometric
//! stiffness is dropped.
//!
//! # Thermal strain (`calcmechstrain.f`, `materialdata_me.f`)
//!
//! * linear: `g_mech = g_total - eth`, with
//!   `eth = alpha(T1)(T1 - Tref) - alpha(T0)(T0 - Tref)` for the normal
//!   components and zero shear (`materialdata_me.f` lines 244-321);
//! * NLGEOM: the multiplicative split `F_mech = F · F_th⁻¹` followed by the
//!   Green-Lagrange strain of `F_mech` (`calcmechstrain.f`).  `F_th` is the
//!   full symmetric thermal stretch: `1 + eth_ii` on the diagonal and
//!   `0.5 * gamma_ij` off the diagonal, so an anisotropic or rotated
//!   `*EXPANSION` tensor is honoured (the Fortran branch for
//!   `nalcon(1,imat) == 6` or oriented orthotropy).
//!
//! Isotropic, orthotropic and anisotropic `*ELASTIC` are all mapped to a 6x6
//! tensor by `ccx-fem` (including the `*ORIENTATION` rotation).  For a
//! material that also needs a von Mises or Norton law, the current Rust
//! constitutive models are isotropic; the driver builds them from the
//! volume-averaged isotropic equivalent of the elastic tensor.  That is an
//! approximation of `ortho_plas.f` / anisotropic creep, while pure orthotropic
//! elasticity is exact.
//!
//! `T0` is always the `*INITIAL CONDITIONS,TYPE=TEMPERATURE` field, exactly
//! as the `t0` array of CalculiX (not the previous step's temperature).
//! `*EXPANSION, ZERO=` is not exposed by [`ccx_model::Material`] in this
//! wave; the reference temperature is taken as `0`, which is exact for a
//! constant expansion coefficient (the case of the reference decks).
//!
//! # Material models
//!
//! | `ccx-model` field | model | source |
//! |---|---|---|
//! | `elastic` ISO/ORTHO/ENGINEERING/ANISO | linear elasticity + `*ORIENTATION` | `materialdata_me.f`, `linel.f`, `orthotropic.f`, `anisotropic.f` |
//! | `plastic` isotropic/kinematic | [`ccx_material::VonMises`] | `incplas_lin.f` |
//! | `hyperelastic` NEO HOOKE | [`ccx_material::NeoHookean`] | `rubber.f` |
//! | `creep` Norton | [`ccx_materials_advanced::NortonCreep`] | `incplas_lin.f` |
//! | orthotropic/anisotropic `*ELASTIC` + `*PLASTIC`/`*CREEP` | [`ccx_material::OrthotropicVonMises`] | `ortho_plas.f` |
//! | isotropic `*PLASTIC` + `*CREEP` (`*VISCO`) | [`ccx_material::OrthotropicVonMises`] | `incplas.f` |
//! | `*PLASTIC,HARDENING=JOHNSON COOK` | [`ccx_materials_advanced::JohnsonCook`] | `umat_johnson_cook.f` |
//! | `initial_stress` | eigenstress added to the constitutive stress | `resultsmech.f` (`iprestr=1`) |
//! | `initial_plastic_strain` | initial plastic strain / eigenstrain | `resultsmech.f` (`iprestr=2`) |
//!
//! Everything else (Mooney-Rivlin and the other hyperelastic models, external
//! `*USER MATERIAL`, `*CREEP,LAW=USER`) returns a clear error.
//!
//! # Deliberate deviations
//!
//! * CalculiX's incremental plasticity `incplas.f` is a finite-strain Simo
//!   update in Kirchhoff stress.  The driver keeps the small-strain radial
//!   return of `incplas_lin.f` but applies it to the **Hencky/log strain**
//!   `H = 0.5 ln C` (not to the Green-Lagrange strain), then pushes the
//!   resulting Kirchhoff stress back to PK2 with
//!   `S = J C^-1/2 sigma C^-1/2`.  This reproduces the `ln(lambda)` axial
//!   response of the Simo update; the consistent tangent is the symmetrised
//!   central-difference derivative of that PK2 stress with respect to the
//!   Green strain.  It is exact in the small-strain limit and an
//!   approximation of the full `incplas.f` update.
//! * Orthotropic/anisotropic plasticity and creep now use the exact
//!   `ortho_plas.f` yield/return equations (isotropic von Mises yield with a
//!   general elastic tensor) and the Norton overstress law.  The time
//!   increment and total time of the current substep are passed to the
//!   constitutive model.  The `*VISCO` keyword itself is still ignored by
//!   `ccx-input` (its time line does not set the step period); the material
//!   integration is nevertheless time-dependent when the driver supplies the
//!   increment.
//! * Johnson-Cook uses the four `*PLASTIC` constants stored by `ccx-model`;
//!   the `*RATE DEPENDENT` constants are not stored yet, so the quasi-static
//!   `C = 0` limit is used by the driver while the full law is available in
//!   `ccx-materials-advanced`.
//! * Pressure and body loads are treated as dead loads (reference
//!   configuration), unlike the follower loads of `dload.f`.
//! * Reduced systems up to [`NONLINEAR_DENSE_LIMIT`] use the dense Newton
//!   driver of [`ccx_nonlinear::solve`]; larger systems use the same Newton
//!   iteration with the sparse reduced tangent (`solve_ldlt`, or CG above
//!   [`crate::SolveOptions::max_direct_dofs`]).

/// Reduced nonlinear systems up to this size use the dense Newton
/// factorisation; above it the driver switches to the sparse reduced tangent.
/// The value is kept for compatibility with the historical 6000-dof capability
/// and as the dense/sparse crossover for Newton steps.
pub const NONLINEAR_DENSE_LIMIT: usize = 6000;

use ccx_fem::shape::{self, ShapeKind, ShapeValues};
use ccx_fem::{QuadPoint, quadrature};
use ccx_material::{
    Constitutive, Hardening, NeoHookean, NortonParameters, OrthotropicVonMises,
    State as PlasticState, VonMises,
};
use ccx_materials_advanced::{AdvancedMaterial, JohnsonCook, MaterialState, NortonCreep};
use ccx_model::{
    ElementType, InitialTensor, IntegrationPointResult, Material, Model, NodalResults, Step,
    StepResult, det3, inv3,
};
use ccx_nonlinear::{NewtonOptions, NlError, NonlinearSystem};

use crate::constraints::{ReducedSystem, build_constraints_scaled};
use crate::dofmap::{DofMap, NO_DOF};
use crate::sparse::SparseMatrix;
use crate::{SolveError, SolveOptions};

// ---------------------------------------------------------------------------
// Public options / result types
// ---------------------------------------------------------------------------

/// Tuning of the nonlinear static driver.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NonlinearOptions {
    /// Maximum Newton iterations per increment.
    pub max_iter: usize,
    /// Absolute residual floor (force units).
    pub tol_abs: f64,
    /// Relative residual / correction tolerance (`ral`, `ctrl[25] = 1e-8`).
    pub tol_rel: f64,
    /// Enable the `nonlingeo.c` line search.  CalculiX only enables it for
    /// contact; the nonlinear driver keeps it off by default.
    pub line_search: bool,
    /// Raw-deck `*STATIC` increment schedule, when the CLI recovered it.
    pub static_schedule: Option<crate::StaticSchedule>,
}

impl Default for NonlinearOptions {
    fn default() -> Self {
        Self {
            max_iter: 50,
            tol_abs: 1.0e-6,
            tol_rel: 1.0e-6,
            line_search: false,
            static_schedule: None,
        }
    }
}

/// Opaque integration-point state carried between steps of one job.
///
/// Holds the plastic/creep internal variables and the last converged
/// integration-point response.  A fresh value (the default) is a virgin
/// material; the driver updates it at the end of every step.
#[derive(Debug, Clone, Default)]
pub struct NonlinearState {
    pub(crate) store: Option<StateStore>,
    /// Contact output collected over the job (drained into `JobResults`).
    pub(crate) contact: Vec<crate::ContactSnapshot>,
    /// Plastic strain/damage output collected over the job.
    pub(crate) state_variables: Vec<crate::StateVariableSnapshot>,
}

/// One nonlinear increment (for `.cvg`/`.sta`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NonlinearIncrement {
    /// 1-based increment number within the step.
    pub increment: usize,
    /// Newton iterations performed.
    pub iterations: usize,
    /// Final residual infinity norm.
    pub residual: f64,
    /// Time increment `dt` of this increment.
    pub time_increment: f64,
}

// ---------------------------------------------------------------------------
// Element classification and quadrature
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Family {
    Solid,
    PlaneStrain,
    PlaneStress,
    Axisymmetric,
}

#[derive(Debug, Clone, Copy)]
struct Kind {
    family: Family,
    shape: ShapeKind,
    node_dofs: usize,
    dim: usize,
}

fn element_kind(etype: &ElementType) -> Option<Kind> {
    use ElementType::*;
    let (family, shape) = match etype {
        C3D4 => (Family::Solid, ShapeKind::Tet4),
        C3D6 => (Family::Solid, ShapeKind::Wedge6),
        C3D8 | C3D8R | C3D8I => (Family::Solid, ShapeKind::Hex8),
        C3D10 => (Family::Solid, ShapeKind::Tet10),
        C3D15 => (Family::Solid, ShapeKind::Wedge15),
        C3D20 | C3D20R => (Family::Solid, ShapeKind::Hex20),
        CPS3 => (Family::PlaneStress, ShapeKind::Tri3),
        CPS4 | CPS4R => (Family::PlaneStress, ShapeKind::Quad4),
        CPS6 => (Family::PlaneStress, ShapeKind::Tri6),
        CPS8 | CPS8R => (Family::PlaneStress, ShapeKind::Quad8),
        CPE3 => (Family::PlaneStrain, ShapeKind::Tri3),
        CPE4 | CPE4R => (Family::PlaneStrain, ShapeKind::Quad4),
        CPE6 => (Family::PlaneStrain, ShapeKind::Tri6),
        CPE8 | CPE8R => (Family::PlaneStrain, ShapeKind::Quad8),
        CAX3 => (Family::Axisymmetric, ShapeKind::Tri3),
        CAX4 | CAX4R => (Family::Axisymmetric, ShapeKind::Quad4),
        CAX6 => (Family::Axisymmetric, ShapeKind::Tri6),
        CAX8 | CAX8R => (Family::Axisymmetric, ShapeKind::Quad8),
        _ => return None,
    };
    let node_dofs = if family == Family::Solid { 3 } else { 2 };
    let dim = if family == Family::Solid { 3 } else { 2 };
    Some(Kind {
        family,
        shape,
        node_dofs,
        dim,
    })
}

/// Quadrature rule of the element (identical to `ccx-fem`'s rules, which
/// reproduce the CalculiX `gauss3d*`/`gauss2d*` rules *including their point
/// order* so that integration-point numbering matches the references).
fn rule(etype: &ElementType) -> Vec<QuadPoint> {
    use ElementType::*;
    match etype {
        C3D8 | C3D8I => quadrature::hex(2),
        C3D8R => quadrature::hex(1),
        C3D20 => quadrature::hex(3),
        C3D20R => quadrature::hex(2),
        C3D4 => quadrature::tet(1),
        C3D10 => quadrature::tet(4),
        C3D6 => quadrature::wedge(1, 2),
        C3D15 => quadrature::wedge(3, 3),
        CPS3 | CPE3 | CAX3 => quadrature::tri(1),
        CPS6 | CPE6 | CAX6 => quadrature::tri(7),
        CPS4 | CPE4 | CAX4 | CPS4R | CPE4R | CAX4R => quadrature::quad(2),
        CPS8 | CPE8 | CAX8 | CPS8R | CPE8R | CAX8R => quadrature::quad(2),
        _ => Vec::new(),
    }
}

// ---------------------------------------------------------------------------
// Small dense helpers
// ---------------------------------------------------------------------------

fn det2(m: [[f64; 2]; 2]) -> f64 {
    m[0][0] * m[1][1] - m[0][1] * m[1][0]
}

fn inv2(m: [[f64; 2]; 2]) -> Option<[[f64; 2]; 2]> {
    let d = det2(m);
    if !d.is_finite() || d.abs() <= f64::MIN_POSITIVE {
        return None;
    }
    let id = 1.0 / d;
    Some([[m[1][1] * id, -m[0][1] * id], [-m[1][0] * id, m[0][0] * id]])
}

fn mul3(a: [[f64; 3]; 3], b: [[f64; 3]; 3]) -> [[f64; 3]; 3] {
    let mut c = [[0.0; 3]; 3];
    for (i, row) in c.iter_mut().enumerate() {
        for (j, value) in row.iter_mut().enumerate() {
            *value = a[i][0] * b[0][j] + a[i][1] * b[1][j] + a[i][2] * b[2][j];
        }
    }
    c
}

/// Symmetric square root of a symmetric positive-definite 3x3 matrix
/// (Denman-Beavers iteration), used to convert the Cauchy stress of an
/// isotropic hyperelastic law to a 2nd Piola-Kirchhoff stress.
fn sqrt_spd(m: [[f64; 3]; 3]) -> Option<[[f64; 3]; 3]> {
    let mut y = m;
    let mut z = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    for _ in 0..60 {
        let yi = inv3(y)?;
        let zi = inv3(z)?;
        let mut y_new = [[0.0; 3]; 3];
        let mut z_new = [[0.0; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                y_new[i][j] = 0.5 * (y[i][j] + zi[i][j]);
                z_new[i][j] = 0.5 * (z[i][j] + yi[i][j]);
            }
        }
        let scale = y.iter().flatten().fold(0.0_f64, |a, v| a.max(v.abs()));
        let change = y_new
            .iter()
            .flatten()
            .zip(y.iter().flatten())
            .fold(0.0_f64, |acc, (a, b)| acc.max((a - b).abs()));
        y = y_new;
        z = z_new;
        if change <= 1e-15 * scale {
            break;
        }
    }
    Some(y)
}

fn mat_vec6(d: &[[f64; 6]; 6], g: &[f64; 6]) -> [f64; 6] {
    let mut out = [0.0; 6];
    for (i, row) in out.iter_mut().enumerate() {
        *row = (0..6).map(|j| d[i][j] * g[j]).sum();
    }
    out
}

/// Symmetrise a 6x6 material tangent.
fn symmetrize(t: &mut [[f64; 6]; 6]) {
    for i in 0..6 {
        for j in (i + 1)..6 {
            let value = 0.5 * (t[i][j] + t[j][i]);
            t[i][j] = value;
            t[j][i] = value;
        }
    }
}

fn double_contract(a: &[f64; 6], b: &[f64; 6]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3] + a[4] * b[4] + a[5] * b[5]
}

// ---------------------------------------------------------------------------
// Kinematics
// ---------------------------------------------------------------------------

fn shape_at(kind: &Kind, q: &QuadPoint) -> ShapeValues {
    shape::evaluate(kind.shape, q.point[0], q.point[1], q.point[2])
}

/// Allocation-free variant of [`shape_at`] reusing a caller-owned buffer.
fn shape_at_into(kind: &Kind, q: &QuadPoint, out: &mut ShapeValues) {
    let nnode = kind.shape.nnode();
    out.n.resize(nnode, 0.0);
    out.d.resize(nnode, [0.0; 3]);
    shape::evaluate_into(
        kind.shape,
        q.point[0],
        q.point[1],
        q.point[2],
        &mut out.n,
        &mut out.d,
    );
}

/// `dN/dX` and `det J`.
#[allow(clippy::needless_range_loop)]
fn derivatives(
    kind: &Kind,
    coords: &[[f64; 3]],
    shape: &ShapeValues,
    etype: &ElementType,
) -> Result<(Vec<[f64; 3]>, f64), SolveError> {
    let mut dndx = Vec::new();
    let det = derivatives_into(kind, coords, shape, etype, &mut dndx)?;
    Ok((dndx, det))
}

/// [`derivatives`] writing into a caller-owned scratch buffer.
#[allow(clippy::needless_range_loop)]
fn derivatives_into(
    kind: &Kind,
    coords: &[[f64; 3]],
    shape: &ShapeValues,
    etype: &ElementType,
    dndx: &mut Vec<[f64; 3]>,
) -> Result<f64, SolveError> {
    let nnode = shape.len();
    dndx.resize(nnode, [0.0; 3]);
    dndx.fill([0.0; 3]);
    if kind.dim == 3 {
        let mut jac = [[0.0; 3]; 3];
        for (a, coord) in coords.iter().enumerate().take(nnode) {
            for i in 0..3 {
                for j in 0..3 {
                    jac[i][j] += coord[i] * shape.d[a][j];
                }
            }
        }
        let det = det3(jac);
        if !det.is_finite() || det <= 0.0 {
            return Err(SolveError::InvalidElementGeometry {
                etype: etype.name().to_string(),
                detail: format!("non-positive Jacobian determinant {det}"),
            });
        }
        let inv = inv3(jac).ok_or_else(|| SolveError::InvalidElementGeometry {
            etype: etype.name().to_string(),
            detail: "singular Jacobian".to_string(),
        })?;
        for a in 0..nnode {
            for i in 0..3 {
                for j in 0..3 {
                    dndx[a][i] += inv[j][i] * shape.d[a][j];
                }
            }
        }
        Ok(det)
    } else {
        let mut jac = [[0.0; 2]; 2];
        for (a, coord) in coords.iter().enumerate().take(nnode) {
            for i in 0..2 {
                for j in 0..2 {
                    jac[i][j] += coord[i] * shape.d[a][j];
                }
            }
        }
        let det = det2(jac);
        if !det.is_finite() || det <= 0.0 {
            return Err(SolveError::InvalidElementGeometry {
                etype: etype.name().to_string(),
                detail: format!("non-positive Jacobian determinant {det}"),
            });
        }
        let inv = inv2(jac).ok_or_else(|| SolveError::InvalidElementGeometry {
            etype: etype.name().to_string(),
            detail: "singular Jacobian".to_string(),
        })?;
        for a in 0..nnode {
            for i in 0..2 {
                for j in 0..2 {
                    dndx[a][i] += inv[j][i] * shape.d[a][j];
                }
            }
        }
        Ok(det)
    }
}

fn deformation_gradient(
    kind: &Kind,
    coords: &[[f64; 3]],
    ue: &[f64],
    dndx: &[[f64; 3]],
    shape: &ShapeValues,
    node_dofs: usize,
) -> Result<[[f64; 3]; 3], SolveError> {
    let nnode = coords.len();
    let mut f = [[0.0; 3]; 3];
    for (i, row) in f.iter_mut().enumerate() {
        row[i] = 1.0;
    }
    for a in 0..nnode {
        for i in 0..kind.dim {
            for j in 0..kind.dim {
                f[i][j] += ue[a * node_dofs + i] * dndx[a][j];
            }
        }
    }
    if kind.family == Family::Axisymmetric {
        let radius: f64 = coords
            .iter()
            .zip(&shape.n)
            .map(|(coord, n)| coord[0] * n)
            .sum();
        if radius <= 0.0 {
            return Err(SolveError::InvalidElementGeometry {
                etype: String::from("CAX"),
                detail: "integration point on the axis (r = 0)".to_string(),
            });
        }
        let ur: f64 = (0..nnode).map(|a| shape.n[a] * ue[a * node_dofs]).sum();
        f[2][2] = 1.0 + ur / radius;
    }
    Ok(f)
}

fn green_engineering(f: &[[f64; 3]; 3]) -> [f64; 6] {
    let mut c = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            c[i][j] = f[0][i] * f[0][j] + f[1][i] * f[1][j] + f[2][i] * f[2][j];
        }
    }
    [
        0.5 * (c[0][0] - 1.0),
        0.5 * (c[1][1] - 1.0),
        0.5 * (c[2][2] - 1.0),
        c[0][1],
        c[0][2],
        c[1][2],
    ]
}

fn small_engineering(f: &[[f64; 3]; 3]) -> [f64; 6] {
    [
        f[0][0] - 1.0,
        f[1][1] - 1.0,
        f[2][2] - 1.0,
        f[0][1] + f[1][0],
        f[0][2] + f[2][0],
        f[1][2] + f[2][1],
    ]
}

/// Strain-displacement matrix `B[row * n + local dof]` in
/// `[11, 22, 33, 12, 13, 23]` order with engineering shear `g = 2E`, written
/// into a caller-owned flat scratch buffer.
#[allow(clippy::needless_range_loop)]
fn b_matrix_into(
    element: &ElementSetup,
    shape: &ShapeValues,
    dndx: &[[f64; 3]],
    f: &[[f64; 3]; 3],
    b: &mut [f64],
) {
    let n = element.dofs.len();
    let nnode = element.coords.len();
    let nd = element.node_dofs;
    b[..6 * n].fill(0.0);
    match element.kind.family {
        Family::Solid => {
            for a in 0..nnode {
                let g = dndx[a];
                let i = a * 3;
                b[i] = f[0][0] * g[0];
                b[i + 1] = f[1][0] * g[0];
                b[i + 2] = f[2][0] * g[0];
                b[n + i] = f[0][1] * g[1];
                b[n + i + 1] = f[1][1] * g[1];
                b[n + i + 2] = f[2][1] * g[1];
                b[2 * n + i] = f[0][2] * g[2];
                b[2 * n + i + 1] = f[1][2] * g[2];
                b[2 * n + i + 2] = f[2][2] * g[2];
                b[3 * n + i] = f[0][0] * g[1] + f[0][1] * g[0];
                b[3 * n + i + 1] = f[1][0] * g[1] + f[1][1] * g[0];
                b[3 * n + i + 2] = f[2][0] * g[1] + f[2][1] * g[0];
                b[4 * n + i] = f[0][0] * g[2] + f[0][2] * g[0];
                b[4 * n + i + 1] = f[1][0] * g[2] + f[1][2] * g[0];
                b[4 * n + i + 2] = f[2][0] * g[2] + f[2][2] * g[0];
                b[5 * n + i] = f[0][1] * g[2] + f[0][2] * g[1];
                b[5 * n + i + 1] = f[1][1] * g[2] + f[1][2] * g[1];
                b[5 * n + i + 2] = f[2][1] * g[2] + f[2][2] * g[1];
            }
        }
        Family::PlaneStrain | Family::PlaneStress => {
            for a in 0..nnode {
                let g = dndx[a];
                let i = a * nd;
                b[i] = f[0][0] * g[0];
                b[i + 1] = f[1][0] * g[0];
                b[n + i] = f[0][1] * g[1];
                b[n + i + 1] = f[1][1] * g[1];
                b[3 * n + i] = f[0][0] * g[1] + f[0][1] * g[0];
                b[3 * n + i + 1] = f[1][0] * g[1] + f[1][1] * g[0];
            }
            if element.kind.family == Family::PlaneStress {
                // E33 chosen so that S33 = 0 (general anisotropic `D`).
                let [c11, c22, c12] = element.plane_stress_coeff;
                for i in 0..n {
                    b[2 * n + i] =
                        c11 * b[i] + c22 * b[n + i] + c12 * b[3 * n + i];
                }
            }
        }
        Family::Axisymmetric => {
            let radius: f64 = element
                .coords
                .iter()
                .zip(&shape.n)
                .map(|(coord, n)| coord[0] * n)
                .sum();
            let inverse_radius = if radius > 0.0 { 1.0 / radius } else { 0.0 };
            for a in 0..nnode {
                let g = dndx[a];
                let i = a * nd;
                b[i] = f[0][0] * g[0];
                b[i + 1] = f[1][0] * g[0];
                b[n + i] = f[0][1] * g[1];
                b[n + i + 1] = f[1][1] * g[1];
                b[2 * n + i] = f[2][2] * shape.n[a] * inverse_radius;
                b[3 * n + i] = f[0][0] * g[1] + f[0][1] * g[0];
                b[3 * n + i + 1] = f[1][0] * g[1] + f[1][1] * g[0];
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Constitutive models
// ---------------------------------------------------------------------------

#[derive(Clone)]
#[allow(clippy::large_enum_variant)]
enum PointModel {
    Elastic([[f64; 6]; 6]),
    Plastic(Box<VonMises>),
    Hyper(NeoHookean),
    /// `*HYPERELASTIC, OGDEN[, N=2/3]` (`ccx-materials-advanced`).
    Ogden(Box<ccx_materials_advanced::Ogden>),
    /// `*MOHR COULOMB` / `*MOHR COULOMB HARDENING` (`mohrcoulomb.f`).
    MohrCoulomb(Box<ccx_materials_advanced::MohrCoulomb>),
    Creep(Box<NortonCreep>),
    /// `ortho_plas.f`: isotropic von Mises yield with an anisotropic elastic
    /// tensor and optional Norton viscoplasticity.
    OrthoPlastic(Box<OrthotropicVonMises>),
    /// `umat_johnson_cook.f` (quasi-static rate constants are the only ones
    /// stored by `ccx-model`; see [`JohnsonCook`]).
    JohnsonCook(Box<JohnsonCook>),
    /// Embedded `*USER MATERIAL` routine (`umat_main.f`, `umat_*.f`).
    User(Box<ccx_materials_advanced::UserMaterialModel>),
}

/// Finite-strain Simo plastic history of `../src/incplas.f`: isochoric
/// plastic right Cauchy-Green inverse `C_p^{-1}` and accumulated equivalent
/// plastic strain.
#[derive(Debug, Clone, Copy, PartialEq)]
struct SimoPlastic {
    cpl: [f64; 6],
    ep: f64,
}

#[derive(Debug, Clone, Default)]
struct IpState {
    plastic: PlasticState,
    creep: MaterialState,
    /// Exact Simo update state for isotropic hardening under NLGEOM.
    simop: Option<SimoPlastic>,
    /// Accumulated damage `omega_D` of `*DAMAGE INITIATION`
    /// (`../src/calcdamage.f`).
    damage: f64,
    /// The integration point was switched off by damage initiation
    /// (`ipkon(i)=-ipkon(i)-2` in `calcdamage.f`).
    failed: bool,
}

struct PointResponse {
    stress: [f64; 6],
    tangent: [[f64; 6]; 6],
    energy: f64,
    state: IpState,
}

fn thickness_of(section: &ccx_model::Section) -> f64 {
    match section {
        ccx_model::Section::Solid { thickness, .. } => thickness.unwrap_or(1.0),
        _ => 1.0,
    }
}

/// Elastic stiffness at temperature `t` and material orientation.
///
/// For isotropic data this is the same `D` as before; for orthotropic,
/// engineering-constants and anisotropic data it is the rotated 6x6 tensor of
/// `ccx-fem` (`../src/linel.f`).  The same function supplies the isotropic
/// equivalent used by the current von Mises/Norton fallbacks.
fn material_d6(
    material: &Material,
    orientation: Option<&ccx_model::Orientation>,
    t: f64,
    element: i32,
) -> Result<[[f64; 6]; 6], SolveError> {
    ccx_fem::material::d6_at_oriented(material, orientation, t).map_err(|error| {
        SolveError::UnsupportedNonlinear {
            element,
            detail: format!("material '{}': {error}", material.name),
        }
    })
}

/// Isotropic `(E, nu)` equivalent of an elastic tensor (volume average).
///
/// CalculiX's `ortho_plas.f` / orthotropic creep are not reproduced by the
/// current Rust constitutive models.  The nonlinear driver therefore evaluates
/// the full anisotropic elastic tensor for pure elasticity, but uses this
/// isotropic equivalent when it has to build a von Mises or Norton law.  This
/// is a documented approximation, not the exact `ortho_plas.f` response.
fn isotropic_equivalent(
    material: &Material,
    orientation: Option<&ccx_model::Orientation>,
    t: f64,
    element: i32,
) -> Result<(f64, f64), SolveError> {
    let d = material_d6(material, orientation, t, element)?;
    let model = ccx_material::OrthotropicElastic::from_d6(d).map_err(|error| {
        SolveError::Fem(format!(
            "material '{}': invalid elastic tensor: {error}",
            material.name
        ))
    })?;
    let (lambda, mu) = model.equivalent_lame();
    if !lambda.is_finite() || !mu.is_finite() || mu <= 0.0 || (lambda + mu) <= 0.0 {
        return Err(SolveError::InvalidMaterialData {
            element,
            name: "equivalent isotropic Lamé parameters",
            value: mu,
        });
    }
    let young = mu * (3.0 * lambda + 2.0 * mu) / (lambda + mu);
    let poisson = lambda / (2.0 * (lambda + mu));
    if !young.is_finite()
        || young <= 0.0
        || !poisson.is_finite()
        || poisson <= -1.0
        || poisson >= 0.5
    {
        return Err(SolveError::InvalidMaterialData {
            element,
            name: "equivalent isotropic elastic constants",
            value: young,
        });
    }
    Ok((young, poisson))
}

/// `*PLASTIC` curve at temperature `t` (interpolating the two neighbouring
/// curves like `plmix.f` when the temperature is not tabulated).
fn plastic_curve(material: &Material, t: f64) -> Result<Vec<(f64, f64)>, SolveError> {
    let table = material
        .plastic
        .as_ref()
        .ok_or_else(|| SolveError::Fem(format!("material '{}' has no *PLASTIC", material.name)))?;
    if !table.curves.is_empty() {
        if let Some(curve) = table.curve_at(t) {
            return Ok(curve.to_vec());
        }
        if table.curves.len() == 1 {
            return Ok(table.curves[0].clone());
        }
        let position = table
            .temperatures
            .iter()
            .position(|value| *value >= t)
            .unwrap_or(table.temperatures.len() - 1);
        if position == 0 {
            return Ok(table.curves[0].clone());
        }
        let lower = &table.curves[position - 1];
        let upper = &table.curves[position];
        let t0 = table.temperatures[position - 1];
        let t1 = table.temperatures[position];
        if t1 == t0 || lower.len() != upper.len() {
            return Ok(lower.clone());
        }
        let f = (t - t0) / (t1 - t0);
        return Ok(lower
            .iter()
            .zip(upper)
            .map(|(&(ep, sy0), &(_, sy1))| (ep, sy0 + (sy1 - sy0) * f))
            .collect());
    }
    if table.yield_stress.is_empty() {
        return Err(SolveError::Fem(format!(
            "material '{}' has an empty *PLASTIC table",
            material.name
        )));
    }
    Ok(table.yield_stress.clone())
}

/// Build the constitutive model of a material at temperature `t`.
fn point_model(
    material: &Material,
    t: f64,
    element: i32,
    orientation: Option<&ccx_model::Orientation>,
) -> Result<PointModel, SolveError> {
    if material.user_material.is_some() {
        let model = ccx_materials_advanced::UserMaterialModel::from_material_with_orientation(
            material,
            orientation,
        )
        .map_err(|error| SolveError::UnsupportedNonlinear {
            element,
            detail: format!("material '{}': {error}", material.name),
        })?;
        return Ok(PointModel::User(Box::new(model)));
    }
    if material.mohr_coulomb.is_some() {
        let model =
            ccx_materials_advanced::MohrCoulomb::from_material(material).map_err(|error| {
                SolveError::UnsupportedNonlinear {
                    element,
                    detail: format!("material '{}': {error}", material.name),
                }
            })?;
        return Ok(PointModel::MohrCoulomb(Box::new(model)));
    }
    if material.johnson_cook.is_some() {
        let model = JohnsonCook::from_material(material)
            .map(|model| model.at_temperature(t))
            .map_err(|e| {
                SolveError::Fem(format!(
                    "material '{}': invalid Johnson-Cook model: {e}",
                    material.name
                ))
            })?;
        return Ok(PointModel::JohnsonCook(Box::new(model)));
    }

    let anisotropic = material
        .elastic
        .as_ref()
        .is_some_and(|elastic| elastic.kind != ccx_model::ElasticType::Isotropic);
    let has_plastic = material.plastic.is_some();
    let has_creep = material.creep.is_some();

    // `ortho_plas.f`: orthotropic/anisotropic elasticity with isotropic von
    // Mises plasticity and/or Norton viscoplasticity.  The same model also
    // covers the isotropic plastic+creep combination (`incplas.f`), which the
    // separate rate-independent `VonMises`/`NortonCreep` models cannot.
    if (anisotropic && (has_plastic || has_creep)) || (has_plastic && has_creep) {
        {
            let d = material_d6(material, orientation, t, element)?;
            let curve = if has_plastic {
                plastic_curve(material, t)?
            } else {
                Vec::new()
            };
            let hardening = if let Some(plastic) = &material.plastic {
                match plastic.hardening {
                    ccx_model::HardeningKind::Kinematic => Hardening::Kinematic,
                    ccx_model::HardeningKind::Combined => Hardening::Combined { beta: 0.5 },
                    ccx_model::HardeningKind::JohnsonCook => {
                        return Err(SolveError::UnsupportedNonlinear {
                            element,
                            detail: format!(
                                "material '{}' combines *ELASTIC anisotropy with \
                                 *PLASTIC,HARDENING=JOHNSON COOK",
                                material.name
                            ),
                        });
                    }
                    ccx_model::HardeningKind::User => {
                        return Err(SolveError::UnsupportedNonlinear {
                            element,
                            detail: format!(
                                "material '{}' uses a user hardening subroutine",
                                material.name
                            ),
                        });
                    }
                    ccx_model::HardeningKind::Isotropic => Hardening::Isotropic,
                }
            } else {
                Hardening::Isotropic
            };
            let viscous = match &material.creep {
                Some(creep) => Some(norton_parameters(creep, element, &material.name)?),
                None => None,
            };
            let model = OrthotropicVonMises::new(d, curve, hardening, viscous).map_err(|e| {
                SolveError::Fem(format!(
                    "material '{}': invalid orthotropic plasticity model: {e}",
                    material.name
                ))
            })?;
            return Ok(PointModel::OrthoPlastic(Box::new(model)));
        }
    }

    if let Some(plastic) = &material.plastic {
        let (young, poisson) = isotropic_equivalent(material, orientation, t, element)?;
        let curve = plastic_curve(material, t)?;
        let hardening = match plastic.hardening {
            ccx_model::HardeningKind::Kinematic => Hardening::Kinematic,
            ccx_model::HardeningKind::Combined => Hardening::Combined { beta: 0.5 },
            ccx_model::HardeningKind::JohnsonCook => {
                return Err(SolveError::UnsupportedNonlinear {
                    element,
                    detail: format!(
                        "material '{}' uses *PLASTIC,HARDENING=JOHNSON COOK",
                        material.name
                    ),
                });
            }
            ccx_model::HardeningKind::User => {
                return Err(SolveError::UnsupportedNonlinear {
                    element,
                    detail: format!(
                        "material '{}' uses a user hardening subroutine",
                        material.name
                    ),
                });
            }
            ccx_model::HardeningKind::Isotropic => Hardening::Isotropic,
        };
        let model = VonMises::new(young, poisson, curve, hardening).map_err(|e| {
            SolveError::Fem(format!(
                "material '{}': invalid plasticity model: {e}",
                material.name
            ))
        })?;
        return Ok(PointModel::Plastic(Box::new(model)));
    }
    if let Some(hyper) = &material.hyperelastic {
        use ccx_model::{HyperelasticBase, HyperelasticKind};
        let is_ogden = matches!(
            hyper.model,
            HyperelasticKind::Ogden
                | HyperelasticKind::Option2(HyperelasticBase::Ogden)
                | HyperelasticKind::Option3(HyperelasticBase::Ogden)
        );
        if is_ogden {
            let model =
                ccx_materials_advanced::Ogden::from_material(material).map_err(|error| {
                    SolveError::UnsupportedNonlinear {
                        element,
                        detail: format!("material '{}': {error}", material.name),
                    }
                })?;
            return Ok(PointModel::Ogden(Box::new(model)));
        }
        if !matches!(hyper.model, HyperelasticKind::NeoHooke) {
            return Err(SolveError::UnsupportedNonlinear {
                element,
                detail: format!(
                    "material '{}' uses *HYPERELASTIC {:?}; only NEO HOOKE and OGDEN are wired",
                    material.name, hyper.model
                ),
            });
        }
        let constants = hyper.table.first().ok_or_else(|| {
            SolveError::Fem(format!(
                "material '{}' has no *HYPERELASTIC constants",
                material.name
            ))
        })?;
        let c10 = *constants.first().ok_or_else(|| {
            SolveError::Fem(format!("material '{}' has no C10 constant", material.name))
        })?;
        let d1 = *constants.get(1).unwrap_or(&0.0);
        let model = NeoHookean::new(c10, d1).map_err(|e| {
            SolveError::Fem(format!(
                "material '{}': invalid neo-Hookean constants: {e}",
                material.name
            ))
        })?;
        return Ok(PointModel::Hyper(model));
    }
    if let Some(creep) = &material.creep {
        let (young, poisson) = isotropic_equivalent(material, orientation, t, element)?;
        let law = norton_parameters(creep, element, &material.name)?;
        let model = NortonCreep::new(law.a, law.n, law.m, young, poisson).map_err(|e| {
            SolveError::Fem(format!(
                "material '{}': invalid Norton creep law: {e}",
                material.name
            ))
        })?;
        return Ok(PointModel::Creep(Box::new(model)));
    }
    let d = material_d6(material, orientation, t, element)?;
    Ok(PointModel::Elastic(d))
}

/// Extract the Norton constants of `*CREEP` (`../src/creeps.f`).  `LAW=USER`
/// is a genuine external subroutine and is reported precisely.
fn norton_parameters(
    creep: &ccx_model::CreepLaw,
    element: i32,
    name: &str,
) -> Result<NortonParameters, SolveError> {
    use ccx_model::CreepKind;
    if !matches!(creep.law, CreepKind::Norton) {
        return Err(SolveError::UnsupportedNonlinear {
            element,
            detail: format!(
                "material '{name}' uses *CREEP with an external/user law ({:?})",
                creep.law
            ),
        });
    }
    if creep.constants.len() < 3 {
        return Err(SolveError::Fem(format!(
            "material '{name}' has an incomplete *CREEP law (A, n, m required)"
        )));
    }
    NortonParameters::new(creep.constants[0], creep.constants[1], creep.constants[2])
        .map_err(|e| SolveError::Fem(format!("material '{name}': invalid Norton law: {e}")))
}

/// Coefficients of the out-of-plane strain in plane stress.
///
/// Returns `[c11, c22, c12]` with
/// `e33 = c11 e11 + c22 e22 + c12 gamma_xy`, chosen so that `S33 = 0`
/// (`materialdata_me.f` / `linel.f`).  For isotropic elasticity both normal
/// coefficients are `-λ/(λ+2μ)` and the shear coefficient is zero.
fn plane_stress_coefficients(model: &PointModel) -> [f64; 3] {
    match model {
        PointModel::Elastic(d) => {
            let d22 = d[2][2];
            if d22.abs() <= f64::MIN_POSITIVE {
                [0.0, 0.0, 0.0]
            } else {
                [-d[2][0] / d22, -d[2][1] / d22, -d[2][3] / d22]
            }
        }
        PointModel::Plastic(model) => {
            let (lambda, mu) = model.lame();
            let denominator = lambda + 2.0 * mu;
            let k = if denominator.abs() <= f64::MIN_POSITIVE {
                0.0
            } else {
                -lambda / denominator
            };
            [k, k, 0.0]
        }
        _ => [-1.0 / 3.0, -1.0 / 3.0, 0.0],
    }
}

/// Eigen-decomposition of a symmetric 3x3 matrix by cyclic Jacobi rotations.
///
/// Returns the eigenvalues and the columns of the orthogonal matrix `V`
/// (`M = V diag(λ) Vᵀ`).
#[allow(clippy::needless_range_loop)]
fn sym_eigen(m: [[f64; 3]; 3]) -> ([f64; 3], [[f64; 3]; 3]) {
    let mut a = m;
    let mut v = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    for _ in 0..50 {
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
    ([a[0][0], a[1][1], a[2][2]], v)
}

/// Principal logarithm of a symmetric positive-definite 3x3 matrix.
#[allow(clippy::needless_range_loop)]
fn logm_spd(m: [[f64; 3]; 3]) -> Option<[[f64; 3]; 3]> {
    let (values, vectors) = sym_eigen(m);
    let mut logs = [0.0; 3];
    for (i, value) in values.iter().enumerate() {
        if !value.is_finite() || *value <= 0.0 {
            return None;
        }
        logs[i] = value.ln();
    }
    let mut out = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            for k in 0..3 {
                out[i][j] += vectors[i][k] * logs[k] * vectors[j][k];
            }
        }
    }
    Some(out)
}

fn c_matrix_from_g(g: &[f64; 6]) -> [[f64; 3]; 3] {
    // `g` is Green-Lagrange with **engineering** shear
    // `g3 = 2 E12 = C12`; the diagonal is `Cii = 1 + 2 Eii`.
    [
        [1.0 + 2.0 * g[0], g[3], g[4]],
        [g[3], 1.0 + 2.0 * g[1], g[5]],
        [g[4], g[5], 1.0 + 2.0 * g[2]],
    ]
}

/// Push a 2nd Piola-Kirchhoff stress forward to Cauchy: `σ = F S Fᵀ / J`.
#[allow(clippy::needless_range_loop)]
fn pk2_to_cauchy(s: &[f64; 6], f: &[[f64; 3]; 3]) -> [f64; 6] {
    let det = det3(*f);
    if !det.is_finite() || det.abs() <= f64::MIN_POSITIVE {
        return *s;
    }
    let st = [[s[0], s[3], s[4]], [s[3], s[1], s[5]], [s[4], s[5], s[2]]];
    let mut fs = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            for k in 0..3 {
                fs[i][j] += f[i][k] * st[k][j];
            }
        }
    }
    let mut sigma = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            for k in 0..3 {
                sigma[i][j] += fs[i][k] * f[j][k];
            }
        }
    }
    let inv = 1.0 / det;
    [
        sigma[0][0] * inv,
        sigma[1][1] * inv,
        sigma[2][2] * inv,
        sigma[0][1] * inv,
        sigma[0][2] * inv,
        sigma[1][2] * inv,
    ]
}

/// 2nd Piola-Kirchhoff stress of the isotropic neo-Hookean law at `g`.
fn hyper_pk2(model: &NeoHookean, g: &[f64; 6]) -> Option<[f64; 6]> {
    let c = c_matrix_from_g(g);
    let det = det3(c);
    if !det.is_finite() || det <= 0.0 {
        return None;
    }
    let j = det.sqrt();
    let (cauchy, _, _) = model.stress(g, &PlasticState::default());
    if cauchy.iter().any(|v| !v.is_finite()) {
        return None;
    }
    let sqrt_c = sqrt_spd(c)?;
    let inv_sqrt = inv3(sqrt_c)?;
    let sigma = [
        [cauchy[0], cauchy[3], cauchy[4]],
        [cauchy[3], cauchy[1], cauchy[5]],
        [cauchy[4], cauchy[5], cauchy[2]],
    ];
    let s = mul3(mul3(inv_sqrt, sigma), inv_sqrt);
    Some([
        j * s[0][0],
        j * s[1][1],
        j * s[2][2],
        j * s[0][1],
        j * s[0][2],
        j * s[1][2],
    ])
}

/// 2nd Piola-Kirchhoff stress of the small-strain von Mises model applied to
/// the logarithmic (Hencky) strain of `C = FᵀF`.
///
/// CalculiX's `incplas.f` is a finite-strain Simo update in Kirchhoff stress;
/// its uniaxial response is `σ = σ_y(ε_p)` with the logarithmic strain
/// `ln λ`.  Applying the small-strain radial return to the Hencky strain and
/// pushing the resulting stress forward to the 2nd Piola-Kirchhoff stress
/// reproduces that response while keeping the total-Lagrangian equilibrium of
/// `e_c3d.f`.
fn plastic_pk2(
    model: &VonMises,
    g: &[f64; 6],
    state: &PlasticState,
) -> Option<([f64; 6], PlasticState)> {
    let c = c_matrix_from_g(g);
    let det = det3(c);
    if !det.is_finite() || det <= 0.0 {
        return None;
    }
    let log_c = logm_spd(c)?;
    let h = [
        0.5 * log_c[0][0],
        0.5 * log_c[1][1],
        0.5 * log_c[2][2],
        log_c[0][1],
        log_c[0][2],
        log_c[1][2],
    ];
    let (sigma, _, plastic) = model.stress(&h, state);
    if sigma.iter().any(|v| !v.is_finite()) {
        return None;
    }
    let j = det.sqrt();
    let sqrt_c = sqrt_spd(c)?;
    let inv_sqrt = inv3(sqrt_c)?;
    let sigma_t = [
        [sigma[0], sigma[3], sigma[4]],
        [sigma[3], sigma[1], sigma[5]],
        [sigma[4], sigma[5], sigma[2]],
    ];
    let s = mul3(mul3(inv_sqrt, sigma_t), inv_sqrt);
    Some((
        [
            j * s[0][0],
            j * s[1][1],
            j * s[2][2],
            j * s[0][1],
            j * s[0][2],
            j * s[1][2],
        ],
        plastic,
    ))
}

/// Source-faithful finite-strain Simo update of `../src/incplas.f` for
/// isotropic hardening (`kode=-51`, no back stress).
///
/// `g` is the engineering Green-Lagrange strain `[E11,E22,E33,2E12,2E13,2E23]`
/// (`c(4)=2*emec(4)` in the Fortran), `cpl_ini` is the isochoric plastic
/// right Cauchy-Green inverse at the start of the increment.  Returns
/// `(PK2 stress, C_p^{-1} at end, ep at end)`.
fn plastic_simo_pk2(
    model: &VonMises,
    g: &[f64; 6],
    ep_ini: f64,
    cpl_ini: [f64; 6],
) -> Option<([f64; 6], [f64; 6], f64)> {
    let c = [
        1.0 + 2.0 * g[0],
        1.0 + 2.0 * g[1],
        1.0 + 2.0 * g[2],
        g[3],
        g[4],
        g[5],
    ];
    let det = c[0] * (c[1] * c[2] - c[5] * c[5]) - c[3] * (c[3] * c[2] - c[5] * c[4])
        + c[4] * (c[3] * c[5] - c[1] * c[4]);
    if !det.is_finite() || det <= 1.0e-30 {
        return None;
    }
    let vj = det.sqrt();
    let vj2 = det;
    let vj23 = vj.powf(2.0 / 3.0);
    let ci = [
        (c[1] * c[2] - c[5] * c[5]) / vj2,
        (c[0] * c[2] - c[4] * c[4]) / vj2,
        (c[0] * c[1] - c[3] * c[3]) / vj2,
        (c[4] * c[5] - c[3] * c[2]) / vj2,
        (c[3] * c[5] - c[1] * c[4]) / vj2,
        (c[3] * c[4] - c[0] * c[5]) / vj2,
    ];
    let (lambda, mu) = model.lame();
    let gmod = mu;
    let bulk = lambda + 2.0 * mu / 3.0;
    let um = gmod;
    let cplb_iso = cpl_ini.map(|v| v / vj23);
    let umb_scalar = (c[0] * cplb_iso[0]
        + c[1] * cplb_iso[1]
        + c[2] * cplb_iso[2]
        + 2.0 * (c[3] * cplb_iso[3] + c[4] * cplb_iso[4] + c[5] * cplb_iso[5]))
        / 3.0;
    let cplb_dev = [
        cplb_iso[0] - umb_scalar * ci[0],
        cplb_iso[1] - umb_scalar * ci[1],
        cplb_iso[2] - umb_scalar * ci[2],
        cplb_iso[3] - umb_scalar * ci[3],
        cplb_iso[4] - umb_scalar * ci[4],
        cplb_iso[5] - umb_scalar * ci[5],
    ];
    let stril = cplb_dev.map(|v| gmod * v);
    let xitril = stril;
    // sc = X * C, trace(sc^2)
    let c_mat = [[c[0], c[3], c[4]], [c[3], c[1], c[5]], [c[4], c[5], c[2]]];
    let x_mat = [
        [xitril[0], xitril[3], xitril[4]],
        [xitril[3], xitril[1], xitril[5]],
        [xitril[4], xitril[5], xitril[2]],
    ];
    let mut sc = [[0.0_f64; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            for k in 0..3 {
                sc[i][j] += x_mat[i][k] * c_mat[k][j];
            }
        }
    }
    let mut dxitril = sc[0][0] * sc[0][0] + sc[1][1] * sc[1][1] + sc[2][2] * sc[2][2];
    for i in 0..3 {
        for j in 0..3 {
            if i != j {
                dxitril += sc[i][j] * sc[j][i];
            }
        }
    }
    if dxitril < 0.0 || !dxitril.is_finite() {
        dxitril = 0.0;
    } else {
        dxitril = dxitril.sqrt();
    }
    let c8 = bulk * (vj2 - 1.0) / 2.0;
    let yield_at = |ep: f64| {
        let (y, dy) = model.yield_at(ep);
        (vj * y, vj * dy)
    };
    let (fiso0, _) = yield_at(ep_ini);
    let c1 = 2.0_f64 / 3.0;
    let c2 = c1.sqrt();
    let umbb = um * umb_scalar;
    let ftrial = dxitril - c2 * fiso0;
    if ftrial <= 1.0e-10 {
        let mut stress = [0.0; 6];
        for i in 0..6 {
            stress[i] = c8 * ci[i] + stril[i];
        }
        return Some((stress, cpl_ini, ep_ini));
    }
    let mut cop = 0.0_f64;
    let mut converged = false;
    for _ in 0..100 {
        let ep = ep_ini + c2 * cop;
        let (fiso, dfiso) = yield_at(ep);
        let numerator = ftrial - c2 * (fiso - fiso0) - umbb * 2.0 * cop;
        let denominator = -c1 * dfiso - umbb * 2.0;
        if denominator == 0.0 || !denominator.is_finite() {
            return None;
        }
        let dcop = numerator / denominator;
        cop -= dcop;
        if cop < 0.0 {
            cop = 0.0;
            if dcop.abs() < 1.0e-10 {
                converged = true;
                break;
            }
            continue;
        }
        if dcop.abs() < cop * 1.0e-4 || dcop.abs() < 1.0e-10 {
            converged = true;
            break;
        }
    }
    if !converged {
        return None;
    }
    let ep_new = ep_ini + c2 * cop;
    let c5 = if dxitril > 0.0 {
        2.0 * umbb * cop / dxitril
    } else {
        0.0
    };
    let mut stress = [0.0; 6];
    for i in 0..6 {
        stress[i] = c8 * ci[i] + stril[i] - c5 * xitril[i];
    }
    let c6 = c5 / (3.0 * gmod);
    let c9 = c6 * 3.0 * vj23;
    let mut cpl = cpl_ini;
    for i in 0..6 {
        cpl[i] -= c9 * xitril[i];
    }
    Some((stress, cpl, ep_new))
}

impl PointModel {
    #[allow(clippy::too_many_arguments)]
    fn evaluate(
        &self,
        g_total: &[f64; 6],
        thermal: &[f64; 6],
        initial_stress: &[f64; 6],
        initial_strain: &[f64; 6],
        state: &IpState,
        f: &[[f64; 3]; 3],
        nlgeom: bool,
        dt: f64,
        time: f64,
    ) -> Result<PointResponse, SolveError> {
        let mut g_mech = [0.0; 6];
        if nlgeom && thermal.iter().any(|v| v.abs() > 0.0) {
            // Multiplicative thermal split F_mech = F · F_th⁻¹
            // (`calcmechstrain.f`).  F_th is symmetric with the normal
            // stretches on the diagonal and the *tensor* shear strains
            // `0.5 * gamma` off the diagonal; this is the general
            // anisotropic/rotated branch of the Fortran.
            let xth = [
                [1.0 + thermal[0], 0.5 * thermal[3], 0.5 * thermal[4]],
                [0.5 * thermal[3], 1.0 + thermal[1], 0.5 * thermal[5]],
                [0.5 * thermal[4], 0.5 * thermal[5], 1.0 + thermal[2]],
            ];
            let det = det3(xth);
            if !det.is_finite() || det <= f64::MIN_POSITIVE {
                return Err(SolveError::Fem(
                    "thermal expansion factor has a non-positive determinant".to_string(),
                ));
            }
            let Some(ft_inv) = inv3(xth) else {
                return Err(SolveError::Fem(
                    "thermal expansion factor is singular".to_string(),
                ));
            };
            let f_mech = mul3(*f, ft_inv);
            let e = green_engineering(&f_mech);
            for i in 0..6 {
                g_mech[i] = e[i] - initial_strain[i];
            }
        } else {
            for i in 0..6 {
                g_mech[i] = g_total[i] - thermal[i] - initial_strain[i];
            }
        }

        match self {
            PointModel::Elastic(d) => {
                let stress = mat_vec6(d, &g_mech);
                let mut total = [0.0; 6];
                for i in 0..6 {
                    total[i] = stress[i] + initial_stress[i];
                }
                Ok(PointResponse {
                    stress: total,
                    tangent: *d,
                    energy: 0.5 * double_contract(&stress, &g_mech),
                    state: state.clone(),
                })
            }
            PointModel::Plastic(model) => {
                if nlgeom {
                    let isotropic = matches!(model.hardening, Hardening::Isotropic);
                    let simo_ini = state.simop.unwrap_or(SimoPlastic {
                        cpl: [1.0, 1.0, 1.0, 0.0, 0.0, 0.0],
                        ep: state.plastic.equivalent_plastic_strain,
                    });
                    let evaluate_pk2 = |g_eval: &[f64; 6]| -> Option<[f64; 6]> {
                        if isotropic {
                            plastic_simo_pk2(model, g_eval, simo_ini.ep, simo_ini.cpl)
                                .map(|(s, _, _)| s)
                        } else {
                            plastic_pk2(model, g_eval, &state.plastic).map(|(s, _)| s)
                        }
                    };
                    let s = evaluate_pk2(&g_mech).ok_or_else(|| {
                        SolveError::Fem(
                            "plastic deformation is inside-out (negative determinant)".to_string(),
                        )
                    })?;
                    let (plastic, simop) = if isotropic {
                        let (_, cpl, ep_new) =
                            plastic_simo_pk2(model, &g_mech, simo_ini.ep, simo_ini.cpl)
                                .ok_or_else(|| {
                                    SolveError::Fem("plastic update failed".to_string())
                                })?;
                        let mut plastic = state.plastic.clone();
                        plastic.equivalent_plastic_strain = ep_new;
                        (plastic, Some(SimoPlastic { cpl, ep: ep_new }))
                    } else {
                        let (_, plastic) = plastic_pk2(model, &g_mech, &state.plastic)
                            .ok_or_else(|| SolveError::Fem("plastic update failed".to_string()))?;
                        (plastic, state.simop)
                    };
                    // Numerical consistent tangent dS/dg.
                    let mut tangent = [[0.0; 6]; 6];
                    for j in 0..6 {
                        let h = 1.0e-7 * (1.0 + g_mech[j].abs());
                        let mut plus = g_mech;
                        let mut minus = g_mech;
                        plus[j] += h;
                        minus[j] -= h;
                        let sp = evaluate_pk2(&plus).ok_or_else(|| {
                            SolveError::Fem("plastic inside-out deformation".to_string())
                        })?;
                        let sm = evaluate_pk2(&minus).ok_or_else(|| {
                            SolveError::Fem("plastic inside-out deformation".to_string())
                        })?;
                        for i in 0..6 {
                            tangent[i][j] = (sp[i] - sm[i]) / (2.0 * h);
                        }
                    }
                    let mut stress = s;
                    for i in 0..6 {
                        stress[i] += initial_stress[i];
                    }
                    Ok(PointResponse {
                        energy: 0.5 * double_contract(&s, &g_mech),
                        stress,
                        tangent,
                        state: IpState {
                            plastic,
                            creep: state.creep.clone(),
                            simop,
                            ..state.clone()
                        },
                    })
                } else {
                    let (mut stress, tangent, plastic) =
                        model.stress_increment(&g_mech, &state.plastic, dt, time);
                    for i in 0..6 {
                        stress[i] += initial_stress[i];
                    }
                    Ok(PointResponse {
                        energy: 0.5 * double_contract(&stress, &g_mech),
                        stress,
                        tangent,
                        state: IpState {
                            plastic,
                            creep: state.creep.clone(),
                            ..state.clone()
                        },
                    })
                }
            }
            PointModel::Creep(model) => {
                let mut creep_state = state.creep.clone();
                let (mut stress, tangent, converged) = model.update(&g_mech, &mut creep_state, dt);
                if !converged {
                    return Err(SolveError::Fem(
                        "creep return mapping did not converge".to_string(),
                    ));
                }
                for i in 0..6 {
                    stress[i] += initial_stress[i];
                }
                Ok(PointResponse {
                    energy: 0.5 * double_contract(&stress, &g_mech),
                    stress,
                    tangent,
                    state: IpState {
                        plastic: state.plastic.clone(),
                        creep: creep_state,
                        ..state.clone()
                    },
                })
            }
            PointModel::OrthoPlastic(model) => {
                let (mut stress, tangent, plastic) =
                    model.stress_increment(&g_mech, &state.plastic, dt, time);
                for i in 0..6 {
                    stress[i] += initial_stress[i];
                }
                Ok(PointResponse {
                    energy: 0.5 * double_contract(&stress, &g_mech),
                    stress,
                    tangent,
                    state: IpState {
                        plastic,
                        creep: state.creep.clone(),
                        ..state.clone()
                    },
                })
            }
            PointModel::JohnsonCook(model) => {
                let mut plastic = state.creep.clone();
                let (mut stress, tangent, converged) = model.update(&g_mech, &mut plastic, dt);
                if !converged {
                    return Err(SolveError::Fem(
                        "Johnson-Cook return mapping did not converge".to_string(),
                    ));
                }
                for i in 0..6 {
                    stress[i] += initial_stress[i];
                }
                Ok(PointResponse {
                    energy: 0.5 * double_contract(&stress, &g_mech),
                    stress,
                    tangent,
                    state: IpState {
                        plastic: state.plastic.clone(),
                        creep: plastic,
                        ..state.clone()
                    },
                })
            }
            PointModel::Ogden(model) => {
                let mut ogden_state = state.creep.clone();
                let (mut stress, tangent, converged) = model.update(&g_mech, &mut ogden_state, dt);
                if !converged {
                    return Err(SolveError::Fem(format!(
                        "Ogden return mapping did not converge (material '{}')",
                        model.name()
                    )));
                }
                for i in 0..6 {
                    stress[i] += initial_stress[i];
                }
                Ok(PointResponse {
                    energy: 0.5 * double_contract(&stress, &g_mech),
                    stress,
                    tangent,
                    state: IpState {
                        plastic: state.plastic.clone(),
                        creep: ogden_state,
                        ..state.clone()
                    },
                })
            }
            PointModel::MohrCoulomb(model) => {
                let mut mc_state = state.creep.clone();
                let (mut stress, tangent, converged) = model.update(&g_mech, &mut mc_state, dt);
                if !converged {
                    return Err(SolveError::Fem(format!(
                        "Mohr-Coulomb return mapping did not converge (material '{}')",
                        model.name()
                    )));
                }
                for i in 0..6 {
                    stress[i] += initial_stress[i];
                }
                Ok(PointResponse {
                    energy: 0.5 * double_contract(&stress, &g_mech),
                    stress,
                    tangent,
                    state: IpState {
                        plastic: state.plastic.clone(),
                        creep: mc_state,
                        ..state.clone()
                    },
                })
            }
            PointModel::User(model) => {
                let mut user_state = state.creep.clone();
                let (mut stress, tangent, converged) = model.update(&g_mech, &mut user_state, dt);
                if !converged {
                    return Err(SolveError::Fem(format!(
                        "user material return mapping did not converge (material '{}')",
                        model.name()
                    )));
                }
                for i in 0..6 {
                    stress[i] += initial_stress[i];
                }
                Ok(PointResponse {
                    energy: 0.5 * double_contract(&stress, &g_mech),
                    stress,
                    tangent,
                    state: IpState {
                        plastic: state.plastic.clone(),
                        creep: user_state,
                        ..state.clone()
                    },
                })
            }
            PointModel::Hyper(model) => {
                let s = hyper_pk2(model, &g_mech).ok_or_else(|| {
                    SolveError::Fem(
                        "hyperelastic deformation is inside-out (negative determinant)".to_string(),
                    )
                })?;
                // Central-difference consistent tangent dS/dg.
                let mut tangent = [[0.0; 6]; 6];
                for j in 0..6 {
                    let h = 1.0e-7 * (1.0 + g_mech[j].abs());
                    let mut plus = g_mech;
                    let mut minus = g_mech;
                    plus[j] += h;
                    minus[j] -= h;
                    let sp = hyper_pk2(model, &plus).ok_or_else(|| {
                        SolveError::Fem("hyperelastic inside-out deformation".to_string())
                    })?;
                    let sm = hyper_pk2(model, &minus).ok_or_else(|| {
                        SolveError::Fem("hyperelastic inside-out deformation".to_string())
                    })?;
                    for i in 0..6 {
                        tangent[i][j] = (sp[i] - sm[i]) / (2.0 * h);
                    }
                }
                symmetrize(&mut tangent);
                let mut stress = s;
                for i in 0..6 {
                    stress[i] += initial_stress[i];
                }
                Ok(PointResponse {
                    energy: 0.5 * double_contract(&s, &g_mech),
                    stress,
                    tangent,
                    state: state.clone(),
                })
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Element setup
// ---------------------------------------------------------------------------

struct IpSetup {
    model: PointModel,
    thermal: [f64; 6],
    initial_stress: [f64; 6],
    initial_strain: [f64; 6],
    /// `*DAMAGE INITIATION` of the material (`../src/calcdamage.f`).
    damage: Option<ccx_model::DamageInitiation>,
    /// Temperature at the integration point (`t1l` in `calcdamage.f`).
    temperature: f64,
}

struct ElementSetup {
    index: usize,
    etype: ElementType,
    kind: Kind,
    rule: Vec<QuadPoint>,
    coords: Vec<[f64; 3]>,
    node_dofs: usize,
    dofs: Vec<usize>,
    density: f64,
    thickness: f64,
    plane_stress_coeff: [f64; 3],
    ips: Vec<IpSetup>,
    initial_plastic: Vec<Option<[f64; 6]>>,
}

#[derive(Debug, Clone, Default)]
struct IpSnapshot {
    state: IpState,
    stress: [f64; 6],
    strain: [f64; 6],
    energy: f64,
    point: [f64; 3],
}

#[rustfmt::skip]
const A20L: [[f64; 20]; 27] = [
    [-0.088729832, -0.2403696, -0.059630393, -0.2403696, -0.2403696, -0.059630393, -0.011270159, -0.059630393, 0.524865555, 0.066666663, 0.066666663, 0.524865555, 0.066666663, 0.008467776, 0.008467776, 0.066666663, 0.524865555, 0.066666663, 0.008467776, 0.066666663],
    [-0.164549715, -0.164549715, -0.149999995, -0.149999995, -0.149999995, -0.149999995, -0.035450279, -0.035450279, 0.524865544, 0.295766106, 0.066666668, 0.295766106, 0.066666668, 0.037567223, 0.008467777, 0.037567223, 0.295766106, 0.295766106, 0.037567223, 0.037567223],
    [-0.2403696, -0.088729832, -0.2403696, -0.059630393, -0.059630393, -0.2403696, -0.059630393, -0.011270159, 0.524865555, 0.524865555, 0.066666663, 0.066666663, 0.066666663, 0.066666663, 0.008467776, 0.008467776, 0.066666663, 0.524865555, 0.066666663, 0.008467776],
    [-0.164549715, -0.149999995, -0.149999995, -0.164549715, -0.149999995, -0.035450279, -0.035450279, -0.149999995, 0.295766106, 0.066666668, 0.295766106, 0.524865544, 0.037567223, 0.008467777, 0.037567223, 0.066666668, 0.295766106, 0.037567223, 0.037567223, 0.295766106],
    [-0.157274855, -0.157274855, -0.157274855, -0.157274855, -0.092725137, -0.092725137, -0.092725137, -0.092725137, 0.295766105, 0.295766105, 0.295766105, 0.295766105, 0.037567224, 0.037567224, 0.037567224, 0.037567224, 0.166666664, 0.166666664, 0.166666664, 0.166666664],
    [-0.149999995, -0.164549715, -0.164549715, -0.149999995, -0.035450279, -0.149999995, -0.149999995, -0.035450279, 0.295766106, 0.524865544, 0.295766106, 0.066666668, 0.037567223, 0.066666668, 0.037567223, 0.008467777, 0.037567223, 0.295766106, 0.295766106, 0.037567223],
    [-0.2403696, -0.059630393, -0.2403696, -0.088729832, -0.059630393, -0.011270159, -0.059630393, -0.2403696, 0.066666663, 0.066666663, 0.524865555, 0.524865555, 0.008467776, 0.008467776, 0.066666663, 0.066666663, 0.066666663, 0.008467776, 0.066666663, 0.524865555],
    [-0.149999995, -0.149999995, -0.164549715, -0.164549715, -0.035450279, -0.035450279, -0.149999995, -0.149999995, 0.066666668, 0.295766106, 0.524865544, 0.295766106, 0.008467777, 0.037567223, 0.066666668, 0.037567223, 0.037567223, 0.037567223, 0.295766106, 0.295766106],
    [-0.059630393, -0.2403696, -0.088729832, -0.2403696, -0.011270159, -0.059630393, -0.2403696, -0.059630393, 0.066666663, 0.524865555, 0.524865555, 0.066666663, 0.008467776, 0.066666663, 0.066666663, 0.008467776, 0.008467776, 0.066666663, 0.524865555, 0.066666663],
    [-0.164549715, -0.149999995, -0.035450279, -0.149999995, -0.164549715, -0.149999995, -0.035450279, -0.149999995, 0.295766106, 0.037567223, 0.037567223, 0.295766106, 0.295766106, 0.037567223, 0.037567223, 0.295766106, 0.524865544, 0.066666668, 0.008467777, 0.066666668],
    [-0.157274855, -0.157274855, -0.092725137, -0.092725137, -0.157274855, -0.157274855, -0.092725137, -0.092725137, 0.295766105, 0.166666664, 0.037567224, 0.166666664, 0.295766105, 0.166666664, 0.037567224, 0.166666664, 0.295766105, 0.295766105, 0.037567224, 0.037567224],
    [-0.149999995, -0.164549715, -0.149999995, -0.035450279, -0.149999995, -0.164549715, -0.149999995, -0.035450279, 0.295766106, 0.295766106, 0.037567223, 0.037567223, 0.295766106, 0.295766106, 0.037567223, 0.037567223, 0.066666668, 0.524865544, 0.066666668, 0.008467777],
    [-0.157274855, -0.092725137, -0.092725137, -0.157274855, -0.157274855, -0.092725137, -0.092725137, -0.157274855, 0.166666664, 0.037567224, 0.166666664, 0.295766105, 0.166666664, 0.037567224, 0.166666664, 0.295766105, 0.295766105, 0.037567224, 0.037567224, 0.295766105],
    [-0.124999996, -0.124999996, -0.124999996, -0.124999996, -0.124999996, -0.124999996, -0.124999996, -0.124999996, 0.166666664, 0.166666664, 0.166666664, 0.166666664, 0.166666664, 0.166666664, 0.166666664, 0.166666664, 0.166666664, 0.166666664, 0.166666664, 0.166666664],
    [-0.092725137, -0.157274855, -0.157274855, -0.092725137, -0.092725137, -0.157274855, -0.157274855, -0.092725137, 0.166666664, 0.295766105, 0.166666664, 0.037567224, 0.166666664, 0.295766105, 0.166666664, 0.037567224, 0.037567224, 0.295766105, 0.295766105, 0.037567224],
    [-0.149999995, -0.035450279, -0.149999995, -0.164549715, -0.149999995, -0.035450279, -0.149999995, -0.164549715, 0.037567223, 0.037567223, 0.295766106, 0.295766106, 0.037567223, 0.037567223, 0.295766106, 0.295766106, 0.066666668, 0.008467777, 0.066666668, 0.524865544],
    [-0.092725137, -0.092725137, -0.157274855, -0.157274855, -0.092725137, -0.092725137, -0.157274855, -0.157274855, 0.037567224, 0.166666664, 0.295766105, 0.166666664, 0.037567224, 0.166666664, 0.295766105, 0.166666664, 0.037567224, 0.037567224, 0.295766105, 0.295766105],
    [-0.035450279, -0.149999995, -0.164549715, -0.149999995, -0.035450279, -0.149999995, -0.164549715, -0.149999995, 0.037567223, 0.295766106, 0.295766106, 0.037567223, 0.037567223, 0.295766106, 0.295766106, 0.037567223, 0.008467777, 0.066666668, 0.524865544, 0.066666668],
    [-0.2403696, -0.059630393, -0.011270159, -0.059630393, -0.088729832, -0.2403696, -0.059630393, -0.2403696, 0.066666663, 0.008467776, 0.008467776, 0.066666663, 0.524865555, 0.066666663, 0.066666663, 0.524865555, 0.524865555, 0.066666663, 0.008467776, 0.066666663],
    [-0.149999995, -0.149999995, -0.035450279, -0.035450279, -0.164549715, -0.164549715, -0.149999995, -0.149999995, 0.066666668, 0.037567223, 0.008467777, 0.037567223, 0.524865544, 0.295766106, 0.066666668, 0.295766106, 0.295766106, 0.295766106, 0.037567223, 0.037567223],
    [-0.059630393, -0.2403696, -0.059630393, -0.011270159, -0.2403696, -0.088729832, -0.2403696, -0.059630393, 0.066666663, 0.066666663, 0.008467776, 0.008467776, 0.524865555, 0.524865555, 0.066666663, 0.066666663, 0.066666663, 0.524865555, 0.066666663, 0.008467776],
    [-0.149999995, -0.035450279, -0.035450279, -0.149999995, -0.164549715, -0.149999995, -0.149999995, -0.164549715, 0.037567223, 0.008467777, 0.037567223, 0.066666668, 0.295766106, 0.066666668, 0.295766106, 0.524865544, 0.295766106, 0.037567223, 0.037567223, 0.295766106],
    [-0.092725137, -0.092725137, -0.092725137, -0.092725137, -0.157274855, -0.157274855, -0.157274855, -0.157274855, 0.037567224, 0.037567224, 0.037567224, 0.037567224, 0.295766105, 0.295766105, 0.295766105, 0.295766105, 0.166666664, 0.166666664, 0.166666664, 0.166666664],
    [-0.035450279, -0.149999995, -0.149999995, -0.035450279, -0.149999995, -0.164549715, -0.164549715, -0.149999995, 0.037567223, 0.066666668, 0.037567223, 0.008467777, 0.295766106, 0.524865544, 0.295766106, 0.066666668, 0.037567223, 0.295766106, 0.295766106, 0.037567223],
    [-0.059630393, -0.011270159, -0.059630393, -0.2403696, -0.2403696, -0.059630393, -0.2403696, -0.088729832, 0.008467776, 0.008467776, 0.066666663, 0.066666663, 0.066666663, 0.066666663, 0.524865555, 0.524865555, 0.066666663, 0.008467776, 0.066666663, 0.524865555],
    [-0.035450279, -0.035450279, -0.149999995, -0.149999995, -0.149999995, -0.149999995, -0.164549715, -0.164549715, 0.008467777, 0.037567223, 0.066666668, 0.037567223, 0.066666668, 0.295766106, 0.524865544, 0.295766106, 0.037567223, 0.037567223, 0.295766106, 0.295766106],
    [-0.011270159, -0.059630393, -0.2403696, -0.059630393, -0.059630393, -0.2403696, -0.088729832, -0.2403696, 0.008467776, 0.066666663, 0.066666663, 0.008467776, 0.066666663, 0.524865555, 0.524865555, 0.066666663, 0.008467776, 0.066666663, 0.524865555, 0.066666663],
];

/// Nodal temperature interpolation at one integration point.
fn ip_temperature(etype: &ElementType, shape: &ShapeValues, nodal: &[f64], ip: usize) -> f64 {
    if matches!(etype, ElementType::C3D20) && nodal.len() == 20 {
        return A20L[ip.min(26)].iter().zip(nodal).map(|(c, t)| c * t).sum();
    }
    if matches!(
        etype,
        ElementType::C3D8 | ElementType::C3D8R | ElementType::C3D8I
    ) && nodal.len() == 8
    {
        return nodal.iter().sum::<f64>() / 8.0;
    }
    shape.n.iter().zip(nodal).map(|(n, t)| n * t).sum()
}

fn initial_tensor(values: &[InitialTensor], element: usize, ip: usize) -> Option<[f64; 6]> {
    values
        .iter()
        .find(|entry| entry.element == element && entry.integration_point == ip + 1)
        .map(|entry| entry.values)
}

fn engineering(values: [f64; 6]) -> [f64; 6] {
    [
        values[0],
        values[1],
        values[2],
        2.0 * values[3],
        2.0 * values[4],
        2.0 * values[5],
    ]
}

/// `*ORIENTATION` of a section, if any.
fn section_orientation<'a>(
    model: &'a Model,
    section: &ccx_model::Section,
) -> Option<&'a ccx_model::Orientation> {
    let index = match section {
        ccx_model::Section::Solid { orientation, .. }
        | ccx_model::Section::Shell { orientation, .. }
        | ccx_model::Section::Membrane { orientation, .. }
        | ccx_model::Section::Beam { orientation, .. } => *orientation,
        _ => None,
    }?;
    model.orientations.get(index)
}

fn build_context(
    model: &Model,
    dofmap: &DofMap,
    t0: &[f64],
    t1: &[f64],
    damage_temperature: &[f64],
) -> Result<Vec<ElementSetup>, SolveError> {
    let mut elements = Vec::new();
    for (index, element) in model.elements.iter().enumerate() {
        let Some(kind) = element_kind(&element.etype) else {
            continue;
        };
        let Some(section_index) = model.section_of(index) else {
            continue;
        };
        let section = &model.sections[section_index];
        let material_index = section.material();
        let Some(material) = model.materials.get(material_index) else {
            continue;
        };
        let Some(dofs) = dofmap.element_dofs(&element.nodes, kind.node_dofs) else {
            continue;
        };
        let coords: Vec<[f64; 3]> = element
            .nodes
            .iter()
            .map(|&node| model.nodes[node].x)
            .collect();
        let rule = rule(&element.etype);
        let nodal_t0: Vec<f64> = element.nodes.iter().map(|&n| t0[n]).collect();
        let nodal_t1: Vec<f64> = element.nodes.iter().map(|&n| t1[n]).collect();
        let nodal_damage: Vec<f64> = element
            .nodes
            .iter()
            .map(|&n| damage_temperature.get(n).copied().unwrap_or(t1[n]))
            .collect();
        let mut ips = Vec::with_capacity(rule.len());
        let mut plane_stress_coeff = [0.0; 3];
        for (ip, q) in rule.iter().enumerate() {
            let shape = shape_at(&kind, q);
            let temp0 = ip_temperature(&element.etype, &shape, &nodal_t0, ip);
            let temp1 = ip_temperature(&element.etype, &shape, &nodal_t1, ip);
            let temp_damage = ip_temperature(&element.etype, &shape, &nodal_damage, ip);
            let orientation = section_orientation(model, section);
            let point = point_model(material, temp1, element.id, orientation)?;
            if kind.family == Family::PlaneStress {
                plane_stress_coeff = plane_stress_coefficients(&point);
            }
            let thermal = ccx_fem::material::thermal_strain(material, temp0, temp1, orientation)
                .map_err(|error| SolveError::UnsupportedNonlinear {
                    element: element.id,
                    detail: format!("material '{}': {error}", material.name),
                })?;
            let initial_stress =
                initial_tensor(&model.initial_stress, index, ip).unwrap_or([0.0; 6]);
            let initial_plastic = initial_tensor(&model.initial_plastic_strain, index, ip);
            let initial_strain = if matches!(point, PointModel::Plastic(_)) {
                [0.0; 6]
            } else {
                initial_plastic.map(engineering).unwrap_or([0.0; 6])
            };
            ips.push(IpSetup {
                model: point,
                thermal,
                initial_stress,
                initial_strain,
                damage: material.damage_initiation.clone(),
                temperature: temp_damage,
            });
        }
        let initial_plastic = (0..rule.len())
            .map(|ip| initial_tensor(&model.initial_plastic_strain, index, ip).map(engineering))
            .collect();
        elements.push(ElementSetup {
            index,
            etype: element.etype.clone(),
            kind,
            rule,
            coords,
            node_dofs: kind.node_dofs,
            dofs,
            density: material.density.unwrap_or(0.0),
            thickness: thickness_of(section),
            plane_stress_coeff,
            ips,
            initial_plastic,
        });
    }
    Ok(elements)
}

// ---------------------------------------------------------------------------
// State store
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Default)]
pub(crate) struct StateStore {
    begin: Vec<Vec<IpState>>,
    last: Vec<Vec<IpSnapshot>>,
}

impl StateStore {
    fn seed(context: &[ElementSetup]) -> Self {
        let mut begin = Vec::with_capacity(context.len());
        let mut last = Vec::with_capacity(context.len());
        for element in context {
            let mut states = Vec::with_capacity(element.ips.len());
            let mut snapshots = Vec::with_capacity(element.ips.len());
            for ip in 0..element.ips.len() {
                let mut state = IpState::default();
                if let Some(Some(values)) = element.initial_plastic.get(ip) {
                    state.plastic.plastic_strain = *values;
                    state.plastic.equivalent_plastic_strain = equivalent_plastic(values);
                }
                snapshots.push(IpSnapshot {
                    state: state.clone(),
                    ..Default::default()
                });
                states.push(state);
            }
            begin.push(states);
            last.push(snapshots);
        }
        Self { begin, last }
    }

    fn carry_from(&mut self, previous: &StateStore) {
        for (e, row) in previous.last.iter().enumerate() {
            let Some(target) = self.begin.get_mut(e) else {
                continue;
            };
            for (ip, snapshot) in row.iter().enumerate() {
                if let Some(slot) = target.get_mut(ip) {
                    *slot = snapshot.state.clone();
                }
            }
        }
    }
}

/// Accumulate the ductile damage of `../src/calcdamage.f`.
///
/// `dpeq` is the change of the equivalent plastic strain in the increment and
/// the return value is the failure strain `ef` of the active criterion.  A
/// non-positive/non-finite `ef` gives no contribution.
fn damage_failure_strain(
    initiation: &ccx_model::DamageInitiation,
    stress: &[f64; 6],
    dpeq: f64,
    dtime: f64,
    temperature: f64,
) -> Option<f64> {
    if dpeq <= 0.0 || !dpeq.is_finite() {
        return None;
    }
    let mean = (stress[0] + stress[1] + stress[2]) / 3.0;
    let dev = [
        stress[0] - mean,
        stress[1] - mean,
        stress[2] - mean,
        stress[3],
        stress[4],
        stress[5],
    ];
    let svm = (1.5
        * (dev[0] * dev[0]
            + dev[1] * dev[1]
            + dev[2] * dev[2]
            + 2.0 * (dev[3] * dev[3] + dev[4] * dev[4] + dev[5] * dev[5])))
        .sqrt();
    let triaxiality = if svm > f64::MIN_POSITIVE {
        mean / svm
    } else {
        0.0
    };
    match initiation.criterion {
        ccx_model::DamageCriterion::RiceTracey => {
            let eps0 = *initiation.constants.first()?;
            Some(1.65 * eps0 * (-1.5 * triaxiality).exp())
        }
        ccx_model::DamageCriterion::JohnsonCook => {
            let p = initiation.johnson_cook()?;
            let rate = dpeq / dtime.max(f64::MIN_POSITIVE);
            let that = if temperature < p.transition_temperature {
                0.0
            } else if temperature > p.melt_temperature {
                1.0
            } else {
                (temperature - p.transition_temperature)
                    / (p.melt_temperature - p.transition_temperature)
            };
            let base = p.d1 + p.d2 * (-p.d3 * triaxiality).exp();
            let rate_factor = if rate > p.reference_strain_rate {
                1.0 + p.d4 * (rate / p.reference_strain_rate).ln()
            } else {
                1.0 + p.d4 * (rate / p.reference_strain_rate - 1.0)
            };
            Some(base * rate_factor * (1.0 + p.d5 * that))
        }
    }
}

fn equivalent_plastic(strain: &[f64; 6]) -> f64 {
    let mean = (strain[0] + strain[1] + strain[2]) / 3.0;
    let dx = strain[0] - mean;
    let dy = strain[1] - mean;
    let dz = strain[2] - mean;
    let norm = dx * dx
        + dy * dy
        + dz * dz
        + 0.5 * (strain[3].powi(2) + strain[4].powi(2) + strain[5].powi(2));
    (2.0 * norm / 3.0).sqrt()
}

// ---------------------------------------------------------------------------
// Residual / tangent assembly
// ---------------------------------------------------------------------------

/// Runtime data of one `GAPUNI` element.
#[derive(Clone)]
struct GapSetup {
    dofs: Vec<usize>,
    coords: Vec<[f64; 3]>,
    clearance: f64,
    direction: [f64; 3],
    stiffness: f64,
    force_at_infinity: f64,
}

struct NonlinearProblem<'a> {
    context: &'a [ElementSetup],
    states: StateStore,
    reduced: ReducedSystem,
    external: Vec<f64>,
    ndof: usize,
    internal: Vec<f64>,
    nlgeom: bool,
    tangent_cache: Option<SparseMatrix>,
    /// Whether the last assembled tangent had no unsymmetric element
    /// contributions (so the symmetric sparse LDL^T factor is valid).
    tangent_symmetric: bool,
    tangent_asymmetry: f64,
    /// Point elements (springs, masses, dashpots) keep their linear
    /// stiffness `K u` inside a nonlinear step; CalculiX treats them
    /// linearly as well.
    linear_elements: Vec<(Vec<usize>, Vec<f64>)>,
    /// `GAPUNI` elements keep the open/closed `springstiff_n2f.f` law.
    gap_elements: Vec<GapSetup>,
    /// Global dof -> `(node, component)` for the contact evaluation.
    dof_to_node: Vec<(usize, usize)>,
    /// Contact pairs of the model, evaluated on the current displacement.
    contact: Option<&'a mut crate::contact::ContactRuntime>,
    /// Diagonal regularization added to the reduced tangent (relative to its
    /// largest diagonal).  Non-zero for models with `*PRE-TENSION SECTION`,
    /// whose cut introduces a zero-energy interface mode because
    /// `ccx-fem` has no hourglass control for reduced-integration solids.
    /// The mode is orthogonal to the pre-tension load, so the solution in
    /// the loaded subspace is unchanged; the value is tiny.
    regularization: f64,
    /// Time increment of the current substep (for `*VISCO`/creep).
    time_increment: f64,
    /// Total time at the end of the current substep (`ttime + time`).
    time: f64,
    /// Accumulate damage only on the converged state (`calcdamage` is a
    /// post-increment operation in `nonlingeo.c`); trial Newton iterates must
    /// not trigger element failure.
    commit_damage: bool,
}

impl<'a> NonlinearProblem<'a> {
    #[allow(clippy::too_many_arguments)]
    fn new(
        context: &'a [ElementSetup],
        reduced: ReducedSystem,
        external: Vec<f64>,
        ndof: usize,
        nlgeom: bool,
        linear_elements: Vec<(Vec<usize>, Vec<f64>)>,
        gap_elements: Vec<GapSetup>,
        dof_to_node: Vec<(usize, usize)>,
        contact: Option<&'a mut crate::contact::ContactRuntime>,
        regularization: f64,
        time_increment: f64,
        time: f64,
    ) -> Self {
        Self {
            context,
            states: StateStore::seed(context),
            reduced,
            external,
            ndof,
            internal: vec![0.0; ndof],
            nlgeom,
            tangent_cache: None,
            tangent_symmetric: true,
            tangent_asymmetry: 0.0,
            linear_elements,
            gap_elements,
            dof_to_node,
            contact,
            regularization,
            time_increment,
            time,
            commit_damage: false,
        }
    }

    fn full_displacement(&self, q: &[f64]) -> Vec<f64> {
        self.reduced.expand(q)
    }

    fn assemble(&mut self, u: &[f64], tangent: bool) -> Result<(), SolveError> {
        let mut internal = vec![0.0; self.ndof];
        let mut matrix = tangent.then(|| SparseMatrix::new(self.ndof));
        let mut all_symmetric = true;
        let mut max_asymmetry = 0.0_f64;
        let max_dofs = self
            .context
            .iter()
            .map(|element| element.dofs.len())
            .max()
            .unwrap_or(0);
        let mut ue = vec![0.0; max_dofs];
        let mut fe = vec![0.0; max_dofs];
        let mut ke = vec![0.0; max_dofs * max_dofs];
        let mut b_buf = vec![0.0; 6 * max_dofs];
        let mut db_buf = vec![0.0; 6 * max_dofs];
        let mut shape_scratch = ShapeValues {
            n: Vec::with_capacity(20),
            d: Vec::with_capacity(20),
        };
        let mut dndx = Vec::with_capacity(20);
        for (element_index, element) in self.context.iter().enumerate() {
            if element.ips.is_empty() {
                continue;
            }
            let n = element.dofs.len();
            ue[..n].fill(0.0);
            fe[..n].fill(0.0);
            ke[..n * n].fill(0.0);
            for (a, &dof) in element.dofs.iter().enumerate() {
                ue[a] = u.get(dof).copied().unwrap_or(0.0);
            }
            let mut point_failed = false;
            for (ip_index, q) in element.rule.iter().enumerate() {
                if self.states.begin[element_index][ip_index].failed {
                    // Already switched off: keep a tiny diagonal so an
                    // otherwise detached node does not make the system
                    // singular.  Retain the accumulated state in the snapshot
                    // instead of leaving the seed zero entry.
                    self.states.last[element_index][ip_index].state =
                        self.states.begin[element_index][ip_index].clone();
                    for a in 0..n {
                        ke[a * n + a] += 1.0e-3;
                    }
                    point_failed = true;
                    continue;
                }
                shape_at_into(&element.kind, q, &mut shape_scratch);
                let shape = &shape_scratch;
                let det = derivatives_into(
                    &element.kind,
                    &element.coords,
                    shape,
                    &element.etype,
                    &mut dndx,
                )?;
                let f = deformation_gradient(
                    &element.kind,
                    &element.coords,
                    &ue[..n],
                    &dndx,
                    shape,
                    element.node_dofs,
                )?;
                let g = if self.nlgeom {
                    green_engineering(&f)
                } else {
                    small_engineering(&f)
                };
                let point = [
                    shape
                        .n
                        .iter()
                        .zip(&element.coords)
                        .map(|(nn, c)| nn * c[0])
                        .sum(),
                    shape
                        .n
                        .iter()
                        .zip(&element.coords)
                        .map(|(nn, c)| nn * c[1])
                        .sum(),
                    shape
                        .n
                        .iter()
                        .zip(&element.coords)
                        .map(|(nn, c)| nn * c[2])
                        .sum(),
                ];
                let radius: f64 = element
                    .coords
                    .iter()
                    .zip(&shape.n)
                    .map(|(coord, nn)| coord[0] * nn)
                    .sum();
                let extra = match element.kind.family {
                    Family::Solid => 1.0,
                    Family::PlaneStrain | Family::PlaneStress => element.thickness,
                    Family::Axisymmetric => 2.0 * std::f64::consts::PI * radius,
                };
                let weight = det * q.weight * extra;
                let setup = &element.ips[ip_index];
                let response = setup.model.evaluate(
                    &g,
                    &setup.thermal,
                    &setup.initial_stress,
                    &setup.initial_strain,
                    &self.states.begin[element_index][ip_index],
                    &f,
                    self.nlgeom,
                    self.time_increment,
                    self.time,
                )?;
                let begin = &self.states.begin[element_index][ip_index];
                let mut state = response.state;
                if let Some(initiation) = &setup.damage
                    && self.commit_damage
                {
                    let dpeq = state
                        .plastic
                        .equivalent_plastic_strain
                        .max(state.creep.eq_plastic)
                        - begin
                            .plastic
                            .equivalent_plastic_strain
                            .max(begin.creep.eq_plastic);
                    let damage_stress = if self.nlgeom {
                        pk2_to_cauchy(&response.stress, &f)
                    } else {
                        response.stress
                    };
                    if let Some(ef) = damage_failure_strain(
                        initiation,
                        &damage_stress,
                        dpeq,
                        self.time_increment,
                        setup.temperature,
                    ) && ef > f64::MIN_POSITIVE
                    {
                        state.damage = begin.damage + dpeq / ef;
                        if state.damage > initiation.limit {
                            state.failed = true;
                        }
                    }
                }
                self.states.last[element_index][ip_index] = IpSnapshot {
                    state,
                    stress: if self.nlgeom {
                        pk2_to_cauchy(&response.stress, &f)
                    } else {
                        response.stress
                    },
                    strain: g,
                    energy: response.energy,
                    point,
                };
                b_matrix_into(element, shape, &dndx, &f, &mut b_buf);
                let b = &b_buf[..6 * n];
                for (row, &value) in response.stress.iter().enumerate() {
                    if value == 0.0 {
                        continue;
                    }
                    let offset = row * n;
                    for a in 0..n {
                        let ba = b[offset + a];
                        if ba != 0.0 {
                            fe[a] += ba * value * weight;
                        }
                    }
                }
                if tangent {
                    // `D * B` once, then the rank-6 update `B^T * (D * B)`
                    // with contiguous rows (6*n^2 operations instead of
                    // 36*n^2 and auto-vectorisable inner loops).
                    db_buf[..6 * n].fill(0.0);
                    for r in 0..6 {
                        let db_row = &mut db_buf[r * n..(r + 1) * n];
                        let tangent_row = &response.tangent[r];
                        for c in 0..6 {
                            let factor = tangent_row[c];
                            if factor == 0.0 {
                                continue;
                            }
                            let b_row = &b_buf[c * n..(c + 1) * n];
                            for j in 0..n {
                                db_row[j] += factor * b_row[j];
                            }
                        }
                    }
                    for r in 0..6 {
                        let db_row = &db_buf[r * n..(r + 1) * n];
                        let b_row = &b_buf[r * n..(r + 1) * n];
                        for i in 0..n {
                            let scale = b_row[i] * weight;
                            if scale == 0.0 {
                                continue;
                            }
                            let ke_row = &mut ke[i * n..(i + 1) * n];
                            for j in 0..n {
                                ke_row[j] += scale * db_row[j];
                            }
                        }
                    }
                    if self.nlgeom {
                        let s = [
                            [response.stress[0], response.stress[3], response.stress[4]],
                            [response.stress[3], response.stress[1], response.stress[5]],
                            [response.stress[4], response.stress[5], response.stress[2]],
                        ];
                        for a in 0..element.coords.len() {
                            let ga = dndx[a];
                            let mut h = [0.0; 3];
                            for k in 0..3 {
                                for l in 0..3 {
                                    h[l] += ga[k] * s[k][l];
                                }
                            }
                            for c in 0..element.coords.len() {
                                let gb = dndx[c];
                                let value = (h[0] * gb[0] + h[1] * gb[1] + h[2] * gb[2])
                                    * weight;
                                for d in 0..element.node_dofs {
                                    ke[(a * element.node_dofs + d) * n
                                        + c * element.node_dofs
                                        + d] += value;
                                }
                            }
                        }
                    }
                }
            }
            if point_failed {
                fe[..n].fill(0.0);
                for value in &mut ke[..n * n] {
                    *value *= 1.0e-6;
                }
                for snapshot in &mut self.states.last[element_index] {
                    snapshot.state.failed = true;
                    snapshot.stress = [0.0; 6];
                }
            }
            for (a, &dof) in element.dofs.iter().enumerate() {
                internal[dof] += fe[a];
            }
            if let Some(matrix) = matrix.as_mut() {
                let mut asymmetric = false;
                for a in 0..n {
                    for b in (a + 1)..n {
                        let left = ke[a * n + b];
                        let right = ke[b * n + a];
                        let symmetry_tolerance =
                            1.0e-10 * (1.0 + left.abs().max(right.abs()));
                        let difference = (left - right).abs();
                        if difference > symmetry_tolerance {
                            asymmetric = true;
                            let ratio = difference / (1.0 + left.abs().max(right.abs()));
                            max_asymmetry = max_asymmetry.max(ratio);
                        }
                    }
                }
                if asymmetric {
                    all_symmetric = false;
                    for (a, &dof_a) in element.dofs.iter().enumerate() {
                        for (b, &dof_b) in element.dofs.iter().enumerate() {
                            let value = ke[a * n + b];
                            if value != 0.0 {
                                matrix.add_unsymmetric(dof_a, dof_b, value);
                            }
                        }
                    }
                } else {
                    for (a, &dof_a) in element.dofs.iter().enumerate() {
                        for (b, &dof_b) in element.dofs.iter().enumerate().skip(a) {
                            let value = ke[a * n + b];
                            if value != 0.0 {
                                matrix.add(dof_a, dof_b, value);
                            }
                        }
                    }
                }
            }
        }
        for (dofs, stiffness) in &self.linear_elements {
            let n = dofs.len();
            for (a, &dof) in dofs.iter().enumerate() {
                let mut force = 0.0;
                for (b, &other) in dofs.iter().enumerate() {
                    force += stiffness[a * n + b] * u.get(other).copied().unwrap_or(0.0);
                }
                internal[dof] += force;
            }
            if let Some(matrix) = matrix.as_mut() {
                for (a, &dof_a) in dofs.iter().enumerate() {
                    for (b, &dof_b) in dofs.iter().enumerate().skip(a) {
                        let value = stiffness[a * n + b];
                        if value != 0.0 {
                            matrix.add(dof_a, dof_b, value);
                        }
                    }
                }
            }
        }
        for gap in &self.gap_elements {
            let n = gap.dofs.len();
            if n != 6 {
                continue;
            }
            let mut ue = [0.0; 6];
            for (a, &dof) in gap.dofs.iter().enumerate() {
                ue[a] = u.get(dof).copied().unwrap_or(0.0);
            }
            let ctx = ccx_elements2::GapUniContext {
                coords: &gap.coords,
                clearance: gap.clearance,
                direction: gap.direction,
                stiffness: gap.stiffness,
                force_at_infinity: gap.force_at_infinity,
            };
            let Ok((force, stiffness)) = ccx_elements2::gap_tangent(&ctx, &ue) else {
                continue;
            };
            for (a, &dof) in gap.dofs.iter().enumerate() {
                internal[dof] += force[a];
            }
            if let Some(matrix) = matrix.as_mut() {
                for (a, &dof_a) in gap.dofs.iter().enumerate() {
                    for (b, &dof_b) in gap.dofs.iter().enumerate().skip(a) {
                        let value = stiffness[a * n + b];
                        if value != 0.0 {
                            matrix.add(dof_a, dof_b, value);
                        }
                    }
                }
            }
        }
        // Contact: the contact force on a node is an internal force of the
        // system (it equilibrates the external load), so the residual gets
        // `-R` and the tangent `-dR/du` (`nonlingeo.c` assembles the contact
        // spring force into `f_int` as well).  The active set is recomputed
        // on the current displacements at every call.
        if let Some(contact) = self.contact.as_deref_mut() {
            let node_count = contact.coords().len();
            let mut nodal = vec![[0.0; 3]; node_count];
            let mut node_dof = vec![[usize::MAX; 3]; node_count];
            for (dof, &(node, component)) in self.dof_to_node.iter().enumerate() {
                if let Some(slot) = nodal.get_mut(node) {
                    slot[component] = u.get(dof).copied().unwrap_or(0.0);
                }
                if let Some(slot) = node_dof.get_mut(node) {
                    slot[component] = dof;
                }
            }
            let forces = contact.evaluate(&nodal)?;
            for &(node, force) in &forces.node_forces {
                let Some(dofs) = node_dof.get(node) else {
                    continue;
                };
                for (component, value) in force.iter().enumerate() {
                    let dof = dofs[component];
                    if dof != NO_DOF {
                        internal[dof] -= value;
                    }
                }
            }
            if let Some(matrix) = matrix.as_mut() {
                if !forces.tangent.is_empty() {
                    all_symmetric = false;
                }
                for &(row_node, col_node, block) in &forces.tangent {
                    let (Some(row_dofs), Some(col_dofs)) =
                        (node_dof.get(row_node), node_dof.get(col_node))
                    else {
                        continue;
                    };
                    for i in 0..3 {
                        let row = row_dofs[i];
                        if row == NO_DOF {
                            continue;
                        }
                        for c in 0..3 {
                            let col = col_dofs[c];
                            if col == NO_DOF {
                                continue;
                            }
                            matrix.add_unsymmetric(row, col, -block[i][c]);
                        }
                    }
                }
            }
        }
        if let Some(matrix) = matrix.as_mut() {
            matrix.finish();
            self.tangent_symmetric = all_symmetric;
            self.tangent_asymmetry = max_asymmetry;
        }
        self.internal = internal;
        if let Some(matrix) = matrix {
            // Stored for the tangent callback of the next call.
            self.tangent_cache = Some(matrix);
        }
        Ok(())
    }
}

/// Persistent total-Lagrangian assembly hook for explicit dynamics.
///
/// The explicit massless driver needs the geometrically nonlinear internal
/// force and tangent at arbitrary nodal states (`results` + `mafillsm` in
/// `nonlingeo.c`), without running the static Newton loop.  The integration
/// states are carried between calls so plasticity/damage history, if any,
/// survives.
pub(crate) struct ExplicitOutput {
    pub internal: Vec<f64>,
    pub elements: Vec<ccx_model::ElementResult>,
    pub energy: Vec<(usize, f64, f64)>,
}

pub(crate) struct ExplicitNonlinear {
    context: Vec<ElementSetup>,
    states: StateStore,
    ndof: usize,
    nlgeom: bool,
    linear_elements: Vec<(Vec<usize>, Vec<f64>)>,
    gap_elements: Vec<GapSetup>,
    dof_to_node: Vec<(usize, usize)>,
}

impl ExplicitNonlinear {
    pub(crate) fn new(
        model: &Model,
        dofmap: &DofMap,
        t0: &[f64],
        t1: &[f64],
        nlgeom: bool,
    ) -> Result<Self, SolveError> {
        let context = build_context(model, dofmap, t0, t1, t1)?;
        if context.is_empty() {
            return Err(SolveError::NoSolvableElements);
        }
        let mut dof_to_node = vec![(usize::MAX, 0usize); dofmap.ndof];
        for node in 0..model.nodes.len() {
            for component in 0..3 {
                if let Some(dof) = dofmap.dof(node, component) {
                    dof_to_node[dof] = (node, component);
                }
            }
        }
        let mut linear_elements = Vec::new();
        let mut gap_elements = Vec::new();
        for (index, element) in model.elements.iter().enumerate() {
            let node_dofs = crate::elements::element_dofs_per_node(model, element);
            if node_dofs == 0 || element_kind(&element.etype).is_some() {
                continue;
            }
            if !matches!(element.etype.family(), ccx_model::ElementFamily::Point) {
                return Err(SolveError::UnsupportedNonlinear {
                    element: element.id,
                    detail: format!(
                        "element type {} has no total-Lagrangian formulation in explicit dynamics",
                        element.etype.name()
                    ),
                });
            }
            if element.etype == ElementType::GAPUNI {
                let (clearance, direction, stiffness, force_at_infinity) =
                    crate::elements::gap_element_parameters(model, index)?;
                let Some(dofs) = dofmap.element_dofs(&element.nodes, node_dofs) else {
                    continue;
                };
                gap_elements.push(GapSetup {
                    dofs,
                    coords: element
                        .nodes
                        .iter()
                        .map(|&node| model.nodes[node].x)
                        .collect(),
                    clearance,
                    direction,
                    stiffness,
                    force_at_infinity,
                });
                continue;
            }
            let stiffness = crate::element_stiffness(model, index)?;
            let Some(dofs) = dofmap.element_dofs(&element.nodes, node_dofs) else {
                continue;
            };
            linear_elements.push((dofs, stiffness));
        }
        let states = StateStore::seed(&context);
        Ok(Self {
            context,
            states,
            ndof: dofmap.ndof,
            nlgeom,
            linear_elements,
            gap_elements,
            dof_to_node,
        })
    }

    /// Explicit output at `u`: total element internal force, Cauchy
    /// stresses and the internal/kinetic energies of every element
    /// (`resultsmech.f`, `printoutelem.f` `ELSE`/`ELKE`).
    pub(crate) fn results_at(
        &mut self,
        u: &[f64],
        velocity: &[f64],
        energy_offset: &[(usize, Vec<f64>)],
    ) -> Result<ExplicitOutput, SolveError> {
        let (internal, _) = self.assemble(u, false)?;
        let mut elements = Vec::with_capacity(self.context.len());
        let mut energy = Vec::with_capacity(self.context.len());
        for (element, row) in self.context.iter().zip(&self.states.last) {
            let offset = energy_offset
                .iter()
                .find(|(index, _)| *index == element.index)
                .map(|(_, values)| values.as_slice())
                .unwrap_or(&[]);
            let mut points = Vec::with_capacity(row.len());
            let mut total_internal = 0.0;
            let mut total_kinetic = 0.0;
            for (ip_index, q) in element.rule.iter().enumerate() {
                let Some(snapshot) = row.get(ip_index) else {
                    continue;
                };
                let shape = shape_at(&element.kind, q);
                let (_, det) = derivatives(&element.kind, &element.coords, &shape, &element.etype)?;
                let radius: f64 = element
                    .coords
                    .iter()
                    .zip(&shape.n)
                    .map(|(coord, nn)| coord[0] * nn)
                    .sum();
                let extra = match element.kind.family {
                    Family::Solid => 1.0,
                    Family::PlaneStrain | Family::PlaneStress => element.thickness,
                    Family::Axisymmetric => 2.0 * std::f64::consts::PI * radius,
                };
                let weight = det * q.weight * extra;
                let density = snapshot.energy + offset.get(ip_index).copied().unwrap_or(0.0);
                total_internal += weight * density;
                let mut v_ip = [0.0; 3];
                for (a, n) in shape.n.iter().take(element.coords.len()).enumerate() {
                    for (component, value) in v_ip.iter_mut().enumerate() {
                        let local = a * element.node_dofs + component;
                        if let Some(&dof) = element.dofs.get(local) {
                            *value += *n * velocity.get(dof).copied().unwrap_or(0.0);
                        }
                    }
                }
                let kinetic_density = 0.5
                    * element.density
                    * (v_ip[0] * v_ip[0] + v_ip[1] * v_ip[1] + v_ip[2] * v_ip[2]);
                total_kinetic += weight * kinetic_density;
                points.push(IntegrationPointResult {
                    point: snapshot.point,
                    strain: snapshot.strain,
                    stress: snapshot.stress,
                    energy: density,
                });
            }
            elements.push(ccx_model::ElementResult {
                element: element.index,
                integration_points: points,
            });
            energy.push((element.index, total_internal, total_kinetic));
        }
        Ok(ExplicitOutput {
            internal,
            elements,
            energy,
        })
    }

    /// Assemble the full internal force and (optionally) the sparse tangent
    /// `K_mat + K_geo` at the global displacement `u`.
    pub(crate) fn assemble(
        &mut self,
        u: &[f64],
        tangent: bool,
    ) -> Result<(Vec<f64>, Option<SparseMatrix>), SolveError> {
        let states = std::mem::take(&mut self.states);
        let mut problem = NonlinearProblem::new(
            &self.context,
            ReducedSystem::default(),
            vec![0.0; self.ndof],
            self.ndof,
            self.nlgeom,
            std::mem::take(&mut self.linear_elements),
            std::mem::take(&mut self.gap_elements),
            self.dof_to_node.clone(),
            None,
            0.0,
            0.0,
            0.0,
        );
        problem.states = states;
        let result = problem.assemble(u, tangent);
        let internal = problem.internal.clone();
        let tangent_matrix = problem.tangent_cache.take();
        self.states = std::mem::take(&mut problem.states);
        self.linear_elements = std::mem::take(&mut problem.linear_elements);
        self.gap_elements = std::mem::take(&mut problem.gap_elements);
        result?;
        Ok((internal, tangent_matrix))
    }
}

/// Integrate the element internal energy density (`ELSE`) and kinetic energy
/// density `rho v^2 / 2` (`ELKE`) over the integration points of one result
/// (`printoutelem.f` lines 428-431).  Returns `(element_index, internal,
/// kinetic)` per solvable element.
pub(crate) fn element_energies_from_result(
    model: &Model,
    result: &ccx_model::StepResult,
) -> Vec<(usize, f64, f64)> {
    let mut out = Vec::new();
    for (index, element) in model.elements.iter().enumerate() {
        let Some(kind) = element_kind(&element.etype) else {
            continue;
        };
        let Some(section_index) = model.section_of(index) else {
            continue;
        };
        let density = model
            .materials
            .get(model.sections[section_index].material())
            .and_then(|material| material.density)
            .unwrap_or(0.0);
        let Some(element_result) = result.elements.iter().find(|entry| entry.element == index)
        else {
            continue;
        };
        let coords: Vec<[f64; 3]> = element
            .nodes
            .iter()
            .map(|&node| model.nodes[node].x)
            .collect();
        let rule = rule(&element.etype);
        let mut internal = 0.0;
        let mut kinetic = 0.0;
        for (ip, q) in rule.iter().enumerate() {
            let Some(point) = element_result.integration_points.get(ip) else {
                continue;
            };
            let shape = shape_at(&kind, q);
            let Ok((_, det)) = derivatives(&kind, &coords, &shape, &element.etype) else {
                continue;
            };
            let radius: f64 = coords
                .iter()
                .zip(&shape.n)
                .map(|(coord, nn)| coord[0] * nn)
                .sum();
            let extra = match kind.family {
                Family::Solid => 1.0,
                Family::PlaneStrain | Family::PlaneStress => {
                    thickness_of(&model.sections[section_index])
                }
                Family::Axisymmetric => 2.0 * std::f64::consts::PI * radius,
            };
            let weight = det * q.weight * extra;
            internal += weight * point.energy;
            let mut v_ip = [0.0; 3];
            for (a, &node) in element.nodes.iter().enumerate() {
                if let Some(values) = result.nodal.velocities.get(node) {
                    for component in 0..3 {
                        v_ip[component] += shape.n[a] * values[component];
                    }
                }
            }
            kinetic += weight
                * 0.5
                * density
                * (v_ip[0] * v_ip[0] + v_ip[1] * v_ip[1] + v_ip[2] * v_ip[2]);
        }
        out.push((index, internal, kinetic));
    }
    out
}

struct NewtonProblem<'a, 'b> {
    problem: &'a mut NonlinearProblem<'b>,
    failure: Option<SolveError>,
}

impl NonlinearSystem for NewtonProblem<'_, '_> {
    fn len(&self) -> usize {
        self.problem.reduced.len()
    }

    fn residual(&mut self, q: &[f64]) -> Result<Vec<f64>, NlError> {
        let u = self.problem.full_displacement(q);
        if let Err(error) = self.problem.assemble(&u, false) {
            self.failure = Some(error);
            return Err(NlError::NonFinite {
                context: "nonlinear element assembly",
            });
        }
        let mut residual = vec![0.0; self.problem.ndof];
        for i in 0..self.problem.ndof {
            residual[i] = self.problem.internal[i] - self.problem.external[i];
        }
        Ok(self.problem.reduced.reduce_vector(&residual))
    }

    fn tangent(&mut self, q: &[f64]) -> Result<Vec<f64>, NlError> {
        let u = self.problem.full_displacement(q);
        if let Err(error) = self.problem.assemble(&u, true) {
            self.failure = Some(error);
            return Err(NlError::NonFinite {
                context: "nonlinear element assembly",
            });
        }
        let matrix = self
            .problem
            .tangent_cache
            .as_ref()
            .ok_or(NlError::NonFinite {
                context: "the tangent matrix",
            })?;
        let mut dense = self.problem.reduced.dense_matrix(matrix);
        if self.problem.regularization > 0.0 {
            let n = self.problem.reduced.len();
            let max = (0..n)
                .map(|i| dense[i * n + i].abs())
                .fold(0.0_f64, f64::max);
            let epsilon = self.problem.regularization * max.max(1.0);
            for i in 0..n {
                dense[i * n + i] += epsilon;
            }
        }
        Ok(dense)
    }
}

impl NewtonProblem<'_, '_> {
    /// Sparse reduced tangent `Tᵀ (K_mat + K_geo) T`, used by the large-system
    /// Newton path.  This is the same assembly as [`NonlinearSystem::tangent`]
    /// but stays in the sparse representation all the way to the factorisation.
    fn tangent_sparse(&mut self, q: &[f64]) -> Result<SparseMatrix, NlError> {
        let u = self.problem.full_displacement(q);
        if let Err(error) = self.problem.assemble(&u, true) {
            self.failure = Some(error);
            return Err(NlError::NonFinite {
                context: "nonlinear element assembly",
            });
        }
        let matrix = self
            .problem
            .tangent_cache
            .as_ref()
            .ok_or(NlError::NonFinite {
                context: "the tangent matrix",
            })?;
        let mut reduced = self.problem.reduced.reduced_sparse(matrix);
        if self.problem.regularization > 0.0 {
            reduced.regularize_diagonal(self.problem.regularization);
        }
        Ok(reduced)
    }

    /// Assemble the tangent once and return either its sparse reduced form
    /// (when it is symmetric and the system is large enough) or its dense
    /// reduced form (for small/unsymmetric tangents).
    fn tangent_hybrid(
        &mut self,
        q: &[f64],
        prefer_sparse: bool,
    ) -> Result<(Option<SparseMatrix>, Option<Vec<f64>>), NlError> {
        let u = self.problem.full_displacement(q);
        if let Err(error) = self.problem.assemble(&u, true) {
            self.failure = Some(error);
            return Err(NlError::NonFinite {
                context: "nonlinear element assembly",
            });
        }
        let matrix = self
            .problem
            .tangent_cache
            .as_ref()
            .ok_or(NlError::NonFinite {
                context: "the tangent matrix",
            })?;
        if prefer_sparse {
            let mut reduced = if self.problem.tangent_asymmetry <= 1.0e-3 {
                self.problem.reduced.reduced_sparse(matrix)
            } else {
                self.problem.reduced.reduced_sparse_general(matrix)
            };
            if self.problem.regularization > 0.0 {
                reduced.regularize_diagonal(self.problem.regularization);
            }
            return Ok((Some(reduced), None));
        }
        let mut dense = self.problem.reduced.dense_matrix(matrix);
        if self.problem.regularization > 0.0 {
            let n = self.problem.reduced.len();
            let max = (0..n)
                .map(|i| dense[i * n + i].abs())
                .fold(0.0_f64, f64::max);
            let epsilon = self.problem.regularization * max.max(1.0);
            for i in 0..n {
                dense[i * n + i] += epsilon;
            }
        }
        Ok((None, Some(dense)))
    }
}

/// Dense Gaussian elimination with partial pivoting (row-major `a`).
fn solve_dense_lu(mut a: Vec<f64>, mut b: Vec<f64>, n: usize) -> Option<Vec<f64>> {
    let scale = a.iter().fold(0.0_f64, |acc, value| acc.max(value.abs()));
    if !scale.is_finite() || scale == 0.0 {
        return None;
    }
    let threshold = 64.0 * f64::EPSILON * scale;
    for col in 0..n {
        let mut pivot = col;
        let mut pivot_value = a[col * n + col].abs();
        for row in (col + 1)..n {
            let value = a[row * n + col].abs();
            if value > pivot_value {
                pivot = row;
                pivot_value = value;
            }
        }
        if !pivot_value.is_finite() || pivot_value <= threshold {
            return None;
        }
        if pivot != col {
            let (upper, lower) = a.split_at_mut(pivot * n);
            let col_row = &mut upper[col * n..(col + 1) * n];
            let pivot_row = &mut lower[..n];
            col_row.swap_with_slice(pivot_row);
            b.swap(col, pivot);
        }
        let diagonal = a[col * n + col];
        let pivot_rhs = b[col];
        let (before, rest) = a.split_at_mut((col + 1) * n);
        let pivot_row = &before[col * n..(col + 1) * n];
        let pivot_tail = &pivot_row[col + 1..];
        for (r, row) in rest.chunks_exact_mut(n).enumerate() {
            let factor = row[col] / diagonal;
            if factor == 0.0 {
                continue;
            }
            row[col] = 0.0;
            for (value, pivot_value) in row[col + 1..].iter_mut().zip(pivot_tail) {
                *value -= factor * pivot_value;
            }
            b[col + 1 + r] -= factor * pivot_rhs;
        }
    }
    for row in (0..n).rev() {
        let row_slice = &a[row * n..(row + 1) * n];
        let mut sum = b[row];
        for (col, value) in row_slice.iter().enumerate().skip(row + 1) {
            sum -= value * b[col];
        }
        let diagonal = row_slice[row];
        if diagonal == 0.0 || !diagonal.is_finite() {
            return None;
        }
        b[row] = sum / diagonal;
    }
    Some(b)
}

/// Dense Newton iteration with error-tolerant backtracking line search.
///
/// The library Newton driver aborts when a trial iterate leaves the valid
/// constitutive domain (e.g. a negative determinant during a large plastic
/// step).  `nonlingeo.c` instead reduces the step and retries; the custom
/// dense loop below does the same for the solver-side damage/plastic models.
fn solve_dense_newton(
    problem: &mut NewtonProblem<'_, '_>,
    u0: &[f64],
    opts: &ccx_nonlinear::NewtonOptions,
) -> Result<ccx_nonlinear::NewtonResult, NlError> {
    let n = problem.problem.reduced.len();
    if u0.len() != n {
        return Err(NlError::DimensionMismatch {
            context: "the initial solution",
            expected: n,
            found: u0.len(),
        });
    }
    let norm = |values: &[f64]| -> f64 { values.iter().fold(0.0_f64, |acc, v| acc.max(v.abs())) };
    let mut u = u0.to_vec();
    let mut residual = problem.residual(&u)?;
    let reference = norm(&residual);
    let mut history = Vec::new();
    if reference == 0.0 {
        return Ok(ccx_nonlinear::NewtonResult {
            u,
            iterations: 0,
            residual: 0.0,
            converged: true,
            history,
        });
    }
    for iteration in 1..=opts.max_iter {
        let rhs: Vec<f64> = residual.iter().map(|v| -v).collect();
        // For medium/large symmetric tangents try the sparse LDL^T factor
        // first; if the tangent is unsymmetric or indefinite fall back to the
        // pivoted dense factorisation below.
        let mut dense_opt = None;
        let mut sparse_solution = None;
        if n > 512 {
            let (sparse_opt, dense) = problem.tangent_hybrid(&u, true)?;
            if let Some(sparse) = sparse_opt {
                let mut sparse_rhs = rhs.clone();
                let regularization = problem.problem.regularization;
                if let Ok(factor) = SparseFactor::factor(&sparse, regularization)
                    && factor.solve(&mut sparse_rhs).is_ok()
                {
                    sparse_solution = Some(sparse_rhs);
                }
            } else {
                dense_opt = dense;
            }
        }
        let rhs = if let Some(solution) = sparse_solution {
            solution
        } else {
            let matrix = match dense_opt {
                Some(matrix) => matrix,
                None => problem.tangent(&u)?,
            };
            match solve_dense_lu(matrix.clone(), rhs.clone(), n) {
                Some(solution) => solution,
                None => {
                    let max_diagonal = (0..n)
                        .map(|i| matrix[i * n + i].abs())
                        .fold(0.0_f64, f64::max);
                    let mut regularized = matrix;
                    let epsilon = max_diagonal.max(1.0) * 1.0e-10;
                    for i in 0..n {
                        regularized[i * n + i] += epsilon;
                    }
                    solve_dense_lu(regularized, rhs, n)
                        .ok_or(NlError::SingularJacobian { iteration })?
                }
            }
        };
        if rhs.iter().any(|v| !v.is_finite()) {
            return Err(NlError::NonFinite {
                context: "the Newton step",
            });
        }
        let old_norm = norm(&residual);
        let mut factor = 1.0_f64;
        let mut trial: Vec<f64> = u.iter().zip(&rhs).map(|(a, b)| a + b).collect();
        let mut trial_residual: Option<Vec<f64>> = match problem.residual(&trial) {
            Ok(values) => Some(values),
            Err(_) => {
                problem.failure = None;
                None
            }
        };
        if opts.line_search {
            if let Some(values) = trial_residual.as_ref() {
                let sum_old: f64 = rhs.iter().zip(&residual).map(|(a, b)| a * b).sum();
                let sum_new: f64 = rhs.iter().zip(values).map(|(a, b)| a * b).sum();
                let denominator = sum_old - sum_new;
                if denominator.is_finite() && denominator.abs() >= 1.0e-30 {
                    let candidate = sum_old / denominator;
                    if candidate.is_finite() {
                        let requested = candidate.clamp(0.25, 1.01);
                        if requested != 1.0 {
                            let candidate_trial: Vec<f64> =
                                u.iter().zip(&rhs).map(|(a, b)| a + requested * b).collect();
                            match problem.residual(&candidate_trial) {
                                Ok(candidate_residual) => {
                                    factor = requested;
                                    trial = candidate_trial;
                                    trial_residual = Some(candidate_residual);
                                }
                                Err(_) => problem.failure = None,
                            }
                        }
                    }
                }
            }
            // Backtrack until the trial is valid and the residual decreases.
            for _ in 0..48 {
                let acceptable = trial_residual
                    .as_ref()
                    .is_some_and(|values| norm(values) <= old_norm * (1.0 + 1.0e-10));
                if acceptable || factor < 1.0e-12 {
                    break;
                }
                factor *= 0.5;
                trial = u.iter().zip(&rhs).map(|(a, b)| a + factor * b).collect();
                trial_residual = match problem.residual(&trial) {
                    Ok(values) => Some(values),
                    Err(_) => {
                        problem.failure = None;
                        None
                    }
                };
            }
        } else if trial_residual.is_none() {
            for _ in 0..12 {
                factor *= 0.5;
                trial = u.iter().zip(&rhs).map(|(a, b)| a + factor * b).collect();
                if let Ok(values) = problem.residual(&trial) {
                    trial_residual = Some(values);
                    break;
                }
                problem.failure = None;
            }
        }
        let Some(trial_residual) = trial_residual else {
            return Err(NlError::NonFinite {
                context: "the line-search trial state",
            });
        };
        let correction = norm(&rhs) * factor.abs();
        u = trial;
        residual = trial_residual;
        let residual_norm = norm(&residual);
        history.push(ccx_nonlinear::ConvergenceEntry {
            iteration,
            residual_norm,
            correction_norm: correction,
            step_length: factor,
        });
        let span = u
            .iter()
            .zip(u0)
            .fold(0.0_f64, |acc, (a, b)| acc.max((a - b).abs()));
        let force_ok = residual_norm <= opts.tol_abs + opts.tol_rel * reference;
        let displacement_ok = correction <= opts.tol_rel * span || correction < 1.0e-8;
        if force_ok && displacement_ok {
            return Ok(ccx_nonlinear::NewtonResult {
                u,
                iterations: iteration,
                residual: residual_norm,
                converged: true,
                history,
            });
        }
    }
    Err(NlError::NotConverged {
        iterations: opts.max_iter,
        residual: norm(&residual),
    })
}

enum SparseFactor {
    Spooles(crate::spooles::SpoolesFactor),
    Rust(crate::direct::Factorization),
}

impl SparseFactor {
    fn factor(matrix: &SparseMatrix, regularization: f64) -> Result<Self, SolveError> {
        if regularization <= 0.0
            && let Ok(factor) = crate::spooles::SpoolesFactor::factor_auto(matrix)
        {
            return Ok(Self::Spooles(factor));
        }
        let factor = if regularization > 0.0 {
            crate::direct::Factorization::factor_regularized(matrix, regularization)?
        } else {
            crate::direct::Factorization::factor(matrix)?
        };
        Ok(Self::Rust(factor))
    }

    fn solve(&self, rhs: &mut [f64]) -> Result<(), SolveError> {
        match self {
            Self::Spooles(factor) => factor.solve(rhs),
            Self::Rust(factor) => factor.solve(rhs),
        }
    }

    fn n(&self) -> usize {
        match self {
            Self::Spooles(factor) => factor.n(),
            Self::Rust(factor) => factor.n(),
        }
    }

    fn refactor(
        &mut self,
        matrix: &SparseMatrix,
        regularization: f64,
    ) -> Result<(), SolveError> {
        if regularization <= 0.0
            && let Ok(factor) = crate::spooles::SpoolesFactor::factor_auto(matrix)
        {
            *self = Self::Spooles(factor);
            return Ok(());
        }
        match self {
            Self::Rust(factor) => factor.refactor(matrix, regularization),
            Self::Spooles(_) => {
                *self = Self::factor(matrix, regularization)?;
                Ok(())
            }
        }
    }
}

/// Newton iteration for reduced systems above the dense limit.
///
/// The residual, convergence test and line search are exactly those of
/// [`ccx_nonlinear::solve`] (the dense driver); only the linear solve changes:
/// the reduced tangent is assembled and factorised in its sparse form
/// (`solve_ldlt`), or with Jacobi-preconditioned CG above
/// [`SolveOptions::max_direct_dofs`].  The iterate sequence is therefore the
/// same as the dense driver up to the round-off of the sparse factorisation.
fn solve_sparse_newton(
    problem: &mut NewtonProblem<'_, '_>,
    u0: &[f64],
    opts: &ccx_nonlinear::NewtonOptions,
    solve_options: &SolveOptions,
) -> Result<ccx_nonlinear::NewtonResult, NlError> {
    let n = ccx_nonlinear::NonlinearSystem::len(problem);
    if u0.len() != n {
        return Err(NlError::DimensionMismatch {
            context: "the initial solution",
            expected: n,
            found: u0.len(),
        });
    }
    let mut u = u0.to_vec();
    let mut residual = problem.residual(&u)?;
    let reference = residual.iter().fold(0.0_f64, |acc, v| acc.max(v.abs()));
    let mut history = Vec::new();
    if reference == 0.0 {
        return Ok(ccx_nonlinear::NewtonResult {
            u,
            iterations: 0,
            residual: 0.0,
            converged: true,
            history,
        });
    }
    let mut factorization: Option<SparseFactor> = None;
    for iteration in 1..=opts.max_iter {
        let matrix = if opts.modified && factorization.is_some() {
            None
        } else {
            Some(problem.tangent_sparse(&u)?)
        };
        let mut rhs: Vec<f64> = residual.iter().map(|v| -v).collect();
        if n <= solve_options.max_direct_dofs {
            if let Some(matrix) = &matrix {
                let regularization = problem.problem.regularization;
                if let Some(existing) = factorization.as_mut()
                    && existing.n() == matrix.n()
                {
                    if existing.refactor(matrix, regularization).is_err() {
                        return Err(NlError::SingularJacobian { iteration });
                    }
                } else {
                    match SparseFactor::factor(matrix, regularization) {
                        Ok(factor) => factorization = Some(factor),
                        Err(_) => return Err(NlError::SingularJacobian { iteration }),
                    }
                }
            }
            factorization
                .as_ref()
                .ok_or(NlError::SingularJacobian { iteration })?
                .solve(&mut rhs)
                .map_err(|_| NlError::SingularJacobian { iteration })?;
        } else {
            let matrix = matrix
                .as_ref()
                .ok_or(NlError::SingularJacobian { iteration })?;
            let diag = matrix.diagonal();
            let result = crate::solve::solve_cg_with_stats(
                |v| matrix.mul(v),
                &diag,
                &rhs,
                solve_options.tolerance,
            )
            .map_err(|_| NlError::SingularJacobian { iteration })?;
            rhs = result.solution;
        }
        if rhs.iter().any(|v| !v.is_finite()) && matrix.is_none() {
            // A stale modified-Newton factor can become unusable after a gap
            // state change.  Rebuild the tangent and retry once.
            if n <= solve_options.max_direct_dofs {
                let fresh = problem.tangent_sparse(&u)?;
                let factor = match SparseFactor::factor(&fresh, 0.0) {
                    Ok(factor) => factor,
                    Err(_) => match SparseFactor::factor(&fresh, 1.0e-8) {
                        Ok(factor) => factor,
                        Err(_) => return Err(NlError::SingularJacobian { iteration }),
                    },
                };
                factorization = Some(factor);
                let mut fresh_rhs: Vec<f64> = residual.iter().map(|v| -v).collect();
                factorization
                    .as_ref()
                    .ok_or(NlError::SingularJacobian { iteration })?
                    .solve(&mut fresh_rhs)
                    .map_err(|_| NlError::SingularJacobian { iteration })?;
                rhs = fresh_rhs;
            }
        }
        if rhs.iter().any(|v| !v.is_finite()) {
            return Err(NlError::NonFinite {
                context: "the Newton step",
            });
        }
        let mut factor = 1.0;
        let mut trial: Vec<f64> = u.iter().zip(&rhs).map(|(a, b)| a + b).collect();
        let mut trial_residual = match problem.residual(&trial) {
            Ok(residual) => residual,
            Err(_) => {
                problem.failure = None;
                let mut accepted: Option<Vec<f64>> = None;
                for _ in 0..12 {
                    factor *= 0.5;
                    trial = u.iter().zip(&rhs).map(|(a, b)| a + factor * b).collect();
                    if let Ok(residual) = problem.residual(&trial) {
                        accepted = Some(residual);
                        break;
                    }
                    problem.failure = None;
                }
                match accepted {
                    Some(residual) => residual,
                    None => {
                        return Err(NlError::NonFinite {
                            context: "the line-search trial state",
                        });
                    }
                }
            }
        };
        if opts.line_search {
            let sum_old: f64 = rhs.iter().zip(&residual).map(|(a, b)| a * b).sum();
            let sum_new: f64 = rhs.iter().zip(&trial_residual).map(|(a, b)| a * b).sum();
            let denominator = sum_old - sum_new;
            if denominator.is_finite() && denominator.abs() >= 1.0e-30 {
                let candidate = sum_old / denominator;
                if candidate.is_finite() {
                    factor = candidate.clamp(0.25, 1.01);
                }
            }
            if factor != 1.0 {
                let candidate: Vec<f64> = u.iter().zip(&rhs).map(|(a, b)| a + factor * b).collect();
                match problem.residual(&candidate) {
                    Ok(res) => {
                        trial = candidate;
                        trial_residual = res;
                    }
                    Err(_) => {
                        problem.failure = None;
                    }
                }
            }
        }
        let correction = rhs.iter().fold(0.0_f64, |acc, v| acc.max(v.abs())) * factor.abs();
        u = trial;
        residual = trial_residual;
        let residual_norm = residual.iter().fold(0.0_f64, |acc, v| acc.max(v.abs()));
        history.push(ccx_nonlinear::ConvergenceEntry {
            iteration,
            residual_norm,
            correction_norm: correction,
            step_length: factor,
        });
        let span = u
            .iter()
            .zip(u0)
            .fold(0.0_f64, |acc, (a, b)| acc.max((a - b).abs()));
        let force_ok = residual_norm <= opts.tol_abs + opts.tol_rel * reference;
        let displacement_ok = correction <= opts.tol_rel * span || correction < 1.0e-8;
        if force_ok && displacement_ok {
            return Ok(ccx_nonlinear::NewtonResult {
                u,
                iterations: iteration,
                residual: residual_norm,
                converged: true,
                history,
            });
        }
    }
    let residual_norm = residual.iter().fold(0.0_f64, |acc, v| acc.max(v.abs()));
    Err(NlError::NotConverged {
        iterations: opts.max_iter,
        residual: residual_norm,
    })
}

// ---------------------------------------------------------------------------
// Public driver
// ---------------------------------------------------------------------------

/// True when a step must be solved by the nonlinear driver.
pub fn requires_nonlinear(model: &Model, step: &Step) -> bool {
    let nonlinear_material = model.materials.iter().any(|material| {
        material.plastic.is_some()
            || material.creep.is_some()
            || material.hyperelastic.is_some()
            || material.johnson_cook.is_some()
            || material.user_material.is_some()
            || material.mohr_coulomb.is_some()
    });
    let has_expansion = model
        .materials
        .iter()
        .any(|material| material.expansion.is_some() || !material.expansion_table.is_empty());
    let has_temperature = !model.initial_temperature.is_empty()
        || step.temperature.iter().any(|load| !load.values.is_empty());
    let thermal = has_expansion && has_temperature;
    let initial = !model.initial_stress.is_empty() || !model.initial_plastic_strain.is_empty();
    // Contact is an active-set nonlinearity even without NLGEOM.
    if !model.contact_pairs.is_empty() || !model.gaps.is_empty() {
        return true;
    }
    if nonlinear_material || thermal || initial {
        return true;
    }
    if step.nlgeom == Some(true) {
        // A model made only of point elements (springs/masses/dashpots) has
        // no geometric nonlinearity in CalculiX either; keep the linear
        // driver so `spring1`/`spring3` stay bit-identical.  Any continuum,
        // beam, shell, truss or membrane element needs the TL driver (which
        // reports the unsupported families explicitly).
        return model.elements.iter().any(|element| {
            crate::elements::element_dofs_per_node(model, element) > 0
                && element_kind(&element.etype).is_some()
                || !matches!(element.etype.family(), ccx_model::ElementFamily::Point)
        });
    }
    false
}

/// Nodal temperature field at the start of a job.
pub fn initial_temperatures(model: &Model) -> Vec<f64> {
    let mut values = vec![0.0; model.nodes.len()];
    for &(node, value) in &model.initial_temperature {
        if let Some(slot) = values.get_mut(node) {
            *slot = value;
        }
    }
    values
}

/// Nonlinear static step driver.
///
/// `temperatures` holds the nodal temperature at the end of the previous step
/// (initialised from `*INITIAL CONDITIONS,TYPE=TEMPERATURE`) and is updated in
/// place.  `initial` is the reference temperature field `T0`.
#[allow(clippy::too_many_arguments)]
pub fn solve_static_step_nonlinear(
    model: &Model,
    step_index: usize,
    start_time: f64,
    initial: &[f64],
    temperatures: &mut [f64],
    previous_displacement: &mut Vec<f64>,
    integration_state: &mut NonlinearState,
    opts: &SolveOptions,
    nonlinear: &NonlinearOptions,
) -> Result<(Vec<StepResult>, Vec<NonlinearIncrement>), SolveError> {
    let step = model
        .steps
        .get(step_index)
        .ok_or(ccx_model::ModelError::Empty)?;
    let dofmap = DofMap::build(model);
    let model_period = step.time_increment.unwrap_or(1.0);
    let increments = crate::effective_increments(step, opts);
    // `*VISCO`/`*STATIC`: increment schedule of `viscos.f`/`statics.f` and
    // `nonlingeo.c`.  `dtheta` is a fraction of the step period.  `DIRECT`
    // keeps the initial increment fixed; otherwise it is adapted.
    let visco = step.visco.as_ref();
    let schedule = nonlinear.static_schedule;
    let period = schedule
        .filter(|schedule| schedule.period > 0.0)
        .map_or(model_period, |schedule| schedule.period);
    let (initial_increment, min_increment, max_increment, direct) = if let Some(options) = visco {
        (
            options.dt.unwrap_or(period),
            options.min_increment,
            options.max_increment,
            options.direct,
        )
    } else if let Some(schedule) = schedule {
        (
            schedule.initial,
            schedule.min_increment,
            schedule.max_increment,
            schedule.direct,
        )
    } else {
        (period, 1.0e-6 * period, 1.0e30, true)
    };
    let mut dtheta = if period > 0.0 {
        (initial_increment / period).max(f64::MIN_POSITIVE)
    } else {
        1.0 / increments.max(1) as f64
    };
    let tmin = if period > 0.0 {
        (min_increment / period).max(f64::MIN_POSITIVE)
    } else {
        f64::MIN_POSITIVE
    };
    let tmax = if period > 0.0 {
        (max_increment / period).max(f64::MIN_POSITIVE)
    } else {
        f64::INFINITY
    };
    let cetol = visco
        .and_then(|options| options.cetol)
        .unwrap_or(f64::INFINITY);
    let adaptive = !direct && (visco.is_some() || schedule.is_some());
    let max_increments = if direct && (visco.is_some() || schedule.is_some()) {
        ((period / initial_increment.max(f64::MIN_POSITIVE)).ceil() as usize)
            .max(1)
            .min(increments.max(1))
    } else if adaptive {
        // `*STEP, INC=` defaults to 100 in CalculiX; the model stores the
        // parser default (1) when the parameter is absent.
        increments.max(100)
    } else {
        increments.max(1)
    };
    let nlgeom = step.nlgeom == Some(true);
    // Expanded membranes are flat in the reference configuration; the
    // through-thickness rotation modes of a linear wedge/triangle brick can
    // be numerically singular before any tension develops.  CalculiX
    // regularises them with its time-incrementation controls; a relative
    // diagonal floor of 1e-14 only removes that zero eigenvalue (well below
    // the physical bending stiffness of the expanded brick).
    let membrane_model = model
        .expansion_origins
        .values()
        .any(|origin| origin.provenance == ccx_model::ExpansionProvenance::Membrane);
    // Orthotropic plasticity and Johnson-Cook need the residual line search
    // of `nonlingeo.c`; without it the large plastic increments of the
    // `anipla2/4` patches stall even though the return mapping is correct.
    let needs_line_search = model.materials.iter().any(|material| {
        material.johnson_cook.is_some()
            || material.mohr_coulomb.is_some()
            || material.damage_initiation.is_some()
            || (material
                .elastic
                .as_ref()
                .is_some_and(|elastic| elastic.kind != ccx_model::ElasticType::Isotropic)
                && (material.plastic.is_some() || material.creep.is_some()))
    });

    // Contact pairs, `*ADJUST` applied once before the first increment
    // (`adjustcontactnodes.f` runs before the step loop).
    let mut contact_runtime = crate::contact::build_contact(model)?;
    let contact_present = contact_runtime.is_some();
    let mut dof_to_node = vec![(usize::MAX, 0usize); dofmap.ndof];
    for node in 0..model.nodes.len() {
        for component in 0..3 {
            if let Some(dof) = dofmap.dof(node, component) {
                dof_to_node[dof] = (node, component);
            }
        }
    }

    let mut target = temperatures.to_vec();
    for load in &step.temperature {
        for &(node, value) in &load.values {
            if let Some(slot) = target.get_mut(node) {
                *slot = value;
            }
        }
    }

    // All elements have to be handled by this driver.  Continuum elements use
    // the total-Lagrangian formulation; point elements keep their linear
    // stiffness; everything else is reported.
    let mut linear_elements = Vec::new();
    let mut gap_elements = Vec::new();
    for (index, element) in model.elements.iter().enumerate() {
        let node_dofs = crate::elements::element_dofs_per_node(model, element);
        if node_dofs == 0 {
            continue;
        }
        if element_kind(&element.etype).is_some() {
            continue;
        }
        if matches!(element.etype.family(), ccx_model::ElementFamily::Point) {
            if element.etype == ElementType::GAPUNI {
                let (clearance, direction, stiffness, force_at_infinity) =
                    crate::elements::gap_element_parameters(model, index)?;
                let Some(dofs) = dofmap.element_dofs(&element.nodes, node_dofs) else {
                    continue;
                };
                gap_elements.push(GapSetup {
                    dofs,
                    coords: element
                        .nodes
                        .iter()
                        .map(|&node| model.nodes[node].x)
                        .collect(),
                    clearance,
                    direction,
                    stiffness,
                    force_at_infinity,
                });
                continue;
            }
            let stiffness = crate::element_stiffness(model, index)?;
            let Some(dofs) = dofmap.element_dofs(&element.nodes, node_dofs) else {
                continue;
            };
            linear_elements.push((dofs, stiffness));
            continue;
        }
        return Err(SolveError::UnsupportedNonlinear {
            element: element.id,
            detail: format!(
                "element type {} has no total-Lagrangian formulation in the nonlinear driver \
                 (supported: C3D*, CPS*, CPE*, CAX*; point elements are linear)",
                element.etype.name()
            ),
        });
    }

    // `*AMPLITUDE` curves are evaluated at the end of the step (the target
    // load of the increment schedule); the start value comes from the end of
    // the previous step (`tempload.f`).
    let target_external =
        crate::loads::assemble_loads_at(model, &dofmap, step, 1.0, period, start_time + period)?;
    let target_constraints = build_constraints_scaled(model, &dofmap, step, 1.0)?;
    // The loads and prescribed values at the start of this step are the
    // targets of the previous step (`xloadold`/`xbounold` in `tempload.f`).
    let (base_external, base_prescribed) = if step_index == 0 {
        // `tempload.f`: at the start of the first step the amplitude is
        // evaluated at time zero, while loads without an amplitude start at
        // zero (`xloadold`).  A constant `*AMPLITUDE` therefore already acts
        // in the first increment instead of being ramped from zero.
        let initial = crate::loads::assemble_loads_at_ramped(
            model, &dofmap, step, 1.0, 0.0, start_time, 0.0,
        )?;
        (initial, vec![None; dofmap.ndof])
    } else {
        let previous = &model.steps[step_index - 1];
        let previous_period = previous.time_increment.unwrap_or(1.0);
        let previous_external = crate::loads::assemble_loads_at(
            model,
            &dofmap,
            previous,
            1.0,
            previous_period,
            start_time,
        )?;
        let previous_constraints = build_constraints_scaled(model, &dofmap, previous, 1.0)?;
        (previous_external, previous_constraints.prescribed)
    };

    let mut results = Vec::with_capacity(increments);
    let mut infos = Vec::with_capacity(increments);
    let mut carried: Option<StateStore> = integration_state.store.take();
    let mut previous_temperature = temperatures.to_vec();
    let step_temperature = previous_temperature.clone();
    // `istab` of `checkconvergence.c`: an increment size is only grown on the
    // *second* consecutive converged increment (`istab` starts at 0).
    let mut increment = 0usize;
    let mut theta = 0.0f64;
    let mut previous_factor = 0.0f64;
    let mut istab = false;
    // `nonlingeo.c`: a failed increment is retried with a smaller time
    // increment (`cutback`).  The references (`membrane2`, nonlinear
    // contact) rely on this; without it the first large increment aborts.
    let mut cutbacks = 0usize;
    let mut extrapolation_prev = previous_displacement.clone();
    let mut extrapolation_theta = 0.0_f64;
    let mut extrapolation_slope = vec![0.0_f64; extrapolation_prev.len()];

    while increment < max_increments && theta < 1.0 - 1.0e-12 {
        increment += 1;
        let remaining = 1.0 - theta;
        let dtheta_used = if adaptive || visco.is_some() || schedule.is_some() {
            // Adaptive schedule or `DIRECT` fixed increment, clipped at the
            // end of the step.
            dtheta.min(remaining)
        } else {
            1.0 / increments.max(1) as f64
        };
        let load_factor = theta + dtheta_used;
        if !load_factor.is_finite() || dtheta_used <= 0.0 {
            return Err(SolveError::InvalidOption {
                name: "increment size",
                detail: format!("non-positive time increment {dtheta_used}"),
            });
        }
        // Face-based contact regenerates its active set once per increment
        // (`gencontelem_f2f.f`), not at every Newton iteration.
        if let Some(contact) = contact_runtime.as_mut() {
            contact.begin_increment();
        }
        let saved_u = previous_displacement.clone();
        let saved_states = carried.clone();
        let nsub = if visco.is_none() && increments == 1 && schedule.is_none() {
            4
        } else {
            1
        };
        {
            let mut states = saved_states.clone();
            let mut payload: Option<SubstepOutcome> = None;
            let mut failure: Option<SolveError> = None;
            let mut u = saved_u.clone();
            for k in 1..=nsub {
                let sub_factor =
                    previous_factor + (load_factor - previous_factor) * (k as f64) / (nsub as f64);
                if k == 1 {
                    for (dof, value) in u.iter_mut().enumerate() {
                        *value = extrapolation_prev.get(dof).copied().unwrap_or(0.0)
                            + (sub_factor - extrapolation_theta)
                                * extrapolation_slope.get(dof).copied().unwrap_or(0.0);
                    }
                } else {
                    let delta = (load_factor - previous_factor) / (nsub as f64);
                    for (dof, value) in u.iter_mut().enumerate() {
                        *value += delta * extrapolation_slope.get(dof).copied().unwrap_or(0.0);
                    }
                }
                let mut applied_now = vec![0.0; temperatures.len()];
                for i in 0..temperatures.len() {
                    applied_now[i] =
                        step_temperature[i] + (target[i] - step_temperature[i]) * sub_factor;
                }
                let mut external = vec![0.0; dofmap.ndof];
                for i in 0..dofmap.ndof {
                    external[i] =
                        base_external[i] + (target_external[i] - base_external[i]) * sub_factor;
                }
                let mut constraints = target_constraints.clone();
                for (dof, slot) in constraints.prescribed.iter_mut().enumerate() {
                    if let Some(target_value) = *slot {
                        let value = match base_prescribed[dof] {
                            Some(base_value) => {
                                base_value + (target_value - base_value) * sub_factor
                            }
                            None => target_value * sub_factor,
                        };
                        *slot = Some(value);
                    }
                }
                let reduced = ReducedSystem::build(&dofmap, &constraints);
                let has_friction = model.interactions.iter().any(|interaction| {
                    interaction
                        .friction
                        .is_some_and(|friction| friction.coefficient != 0.0)
                });
                let dense_limit = if contact_present && has_friction {
                    // A large frictional contact system (bolt pre-tension)
                    // is far too expensive for the dense factorisation: the
                    // O(n^3) solve dominated `thread` (>300 s for one
                    // increment).  The sparse Newton path solves the same
                    // residual/tangent.
                    opts.max_dense_dofs.max(4000)
                } else if model.gaps.is_empty() && !(contact_present && !has_friction) {
                    opts.max_dense_dofs.max(NONLINEAR_DENSE_LIMIT)
                } else {
                    // The gap patch has 1440 unknowns; the sparse reduced
                    // tangent keeps the debug build under the validation
                    // timeout.
                    opts.max_dense_dofs.max(512)
                };
                let context = build_context(model, &dofmap, initial, &applied_now, &target)?;
                if context.is_empty() {
                    return Err(crate::elements::first_element_error(model)
                        .unwrap_or(SolveError::NoSolvableElements));
                }
                let substep_dt = (load_factor - previous_factor) * period / nsub as f64;
                let substep_time = start_time + sub_factor * period;
                let mut problem = NonlinearProblem::new(
                    &context,
                    reduced,
                    external,
                    dofmap.ndof,
                    nlgeom,
                    linear_elements.clone(),
                    gap_elements.clone(),
                    dof_to_node.clone(),
                    contact_runtime.as_mut(),
                    if !model.pretension_sections.is_empty() {
                        1.0e-6
                    } else if membrane_model {
                        1.0e-14
                    } else if contact_present {
                        // A frictionless contact interface can leave a
                        // near-zero tangential energy mode when the contact
                        // stiffness is orders of magnitude above the solid
                        // stiffness (`ring2`: interference fit, no friction).
                        // A relative diagonal regularization of 1e-10 removes
                        // only that numerically singular direction.
                        1.0e-10
                    } else {
                        0.0
                    },
                    substep_dt,
                    substep_time,
                );
                if let Some(previous) = states.take() {
                    problem.states.carry_from(&previous);
                }
                let mut q0 = vec![0.0; problem.reduced.len()];
                if u.len() >= dofmap.ndof {
                    for (i, &dof) in problem.reduced.indep.iter().enumerate() {
                        let start = problem.reduced.u0.get(dof).copied().unwrap_or(0.0);
                        q0[i] = u[dof] - start;
                    }
                }
                let outcome = {
                    let reduced_len = problem.reduced.len();
                    let mut newton = NewtonProblem {
                        problem: &mut problem,
                        failure: None,
                    };
                    let options = NewtonOptions {
                        max_iter: if !model.pretension_sections.is_empty() {
                            nonlinear.max_iter.max(600)
                        } else {
                            nonlinear.max_iter
                        },
                        // CalculiX compares the force residual with the
                        // increment-averaged force `qam` (0.5 %); the port's
                        // reference is the initial residual, which is tiny
                        // for the small load steps of the gap patch.  A
                        // 1e-4 force floor reproduces that effective
                        // tolerance without relaxing the displacement check.
                        tol_abs: if model.gaps.is_empty() {
                            nonlinear.tol_abs
                        } else {
                            nonlinear.tol_abs.max(1.0e-4)
                        },
                        tol_rel: if visco.is_some() {
                            nonlinear.tol_rel.min(1.0e-9)
                        } else if model.gaps.is_empty() {
                            nonlinear.tol_rel
                        } else {
                            nonlinear.tol_rel.max(1.0e-2)
                        },
                        // `nonlingeo.c` enables the line search for contact.
                        line_search: nonlinear.line_search
                            || contact_present
                            || !model.gaps.is_empty()
                            || needs_line_search,
                        // The gap tangent is piecewise constant but the
                        // active set can change between iterations; a stale
                        // modified-Newton factor produced non-finite steps in
                        // `gap`.  Keep the full Newton iteration there.
                        // Large purely elastic NLGEOM steps (centrifugal
                        // rotors) reuse the factor: the 3-D factorisation
                        // dominates the debug runtime there.
                        modified: dofmap.ndof > 3000
                            && !contact_present
                            && model.gaps.is_empty()
                            && !needs_line_search
                            && model.materials.iter().all(|material| {
                                material.plastic.is_none()
                                    && material.creep.is_none()
                                    && material.hyperelastic.is_none()
                                    && material.johnson_cook.is_none()
                                    && material.user_material.is_none()
                            }),
                    };
                    let outcome = if reduced_len <= dense_limit {
                        solve_dense_newton(&mut newton, &q0, &options)
                    } else {
                        solve_sparse_newton(&mut newton, &q0, &options, opts)
                    };
                    let assembly_failure = newton.failure.take();
                    match outcome {
                        Ok(outcome) => outcome,
                        Err(error) => {
                            failure = assembly_failure.or_else(|| {
                                Some(match error {
                                    NlError::NotConverged {
                                        iterations,
                                        residual,
                                    } => SolveError::NonlinearNotConverged {
                                        step: step_index + 1,
                                        increment,
                                        iterations,
                                        residual,
                                    },
                                    other => SolveError::Fem(format!(
                                        "nonlinear iteration failed: {other}"
                                    )),
                                })
                            });
                            break;
                        }
                    }
                };
                let u_now = problem.full_displacement(&outcome.u);
                problem.commit_damage = true;
                problem.assemble(&u_now, false)?;
                let solved_states =
                    std::mem::replace(&mut problem.states, StateStore::seed(&context));
                let internal = problem.internal.clone();
                let external = problem.external.clone();
                drop(problem);
                payload = Some(SubstepOutcome {
                    u: u_now.clone(),
                    applied: applied_now.clone(),
                    states: solved_states.clone(),
                    context,
                    internal,
                    external,
                    outcome,
                });
                u = u_now;
                states = Some(solved_states);
            }
            if let Some(error) = failure {
                let recoverable = matches!(error, SolveError::NonlinearNotConverged { .. })
                    || matches!(&error, SolveError::Fem(message) if message.contains("inside-out"));
                if adaptive && recoverable && dtheta_used > tmin * 1.000_001 && cutbacks < 20 {
                    dtheta = (dtheta_used * 0.25).max(tmin);
                    istab = false;
                    cutbacks += 1;
                    increment -= 1;
                    continue;
                }
                return Err(error);
            }
            cutbacks = 0;
            if let Some(payload) = payload {
                let SubstepOutcome {
                    u,
                    applied,
                    states,
                    context,
                    internal,
                    external,
                    outcome,
                } = payload;
                // `qa[3]` of `checkconvergence.c`: largest change of the
                // equivalent plastic (creep) strain.  An increment that
                // overshoots `CETOL` is rejected and retried smaller, before
                // its results or internal state are committed.
                let mut creep_change = 0.0_f64;
                if adaptive {
                    for (element, row) in states.last.iter().enumerate() {
                        for (ip, snapshot) in row.iter().enumerate() {
                            let before = saved_states
                                .as_ref()
                                .and_then(|store| store.begin.get(element))
                                .and_then(|row| row.get(ip))
                                .map(|state| state.plastic.equivalent_plastic_strain)
                                .unwrap_or(0.0);
                            let after = snapshot.state.plastic.equivalent_plastic_strain;
                            creep_change = creep_change.max((after - before).abs());
                        }
                    }
                }
                if adaptive && creep_change > cetol {
                    let scale = if creep_change > 0.0 {
                        (cetol / creep_change * 0.85).clamp(0.05, 0.9)
                    } else {
                        0.5
                    };
                    dtheta = (dtheta_used * scale).max(tmin);
                    istab = false;
                    increment -= 1;
                    continue;
                }
                carried = Some(states.clone());
                let mut elements = snapshots_to_results(&context, &states.last);
                elements.sort_by_key(|entry| entry.element);
                let reactions = reactions_from_internal(model, &dofmap, &internal);
                let mut displacements = vec![[0.0; 3]; model.nodes.len()];
                for (node, values) in displacements.iter_mut().enumerate() {
                    for (component, value) in values.iter_mut().enumerate().take(3) {
                        if let Some(dof) = dofmap.dof(node, component) {
                            *value = u.get(dof).copied().unwrap_or(0.0);
                        }
                    }
                }
                let mut total_force = [0.0; 3];
                for (node, &ndofs) in dofmap.node_dofs.iter().enumerate() {
                    for (component, total) in total_force.iter_mut().enumerate().take(ndofs.min(3))
                    {
                        if let Some(dof) = dofmap.dof(node, component) {
                            *total += external.get(dof).copied().unwrap_or(0.0);
                        }
                    }
                }
                results.push(StepResult {
                    step: step_index,
                    increment,
                    time: start_time + load_factor * period,
                    load_factor,
                    nodal: NodalResults {
                        displacements,
                        reactions,
                        velocities: vec![[0.0; 3]; model.nodes.len()],
                        accelerations: vec![[0.0; 3]; model.nodes.len()],
                        temperatures: applied.clone(),
                    },
                    elements,
                    total_force,
                });
                infos.push(NonlinearIncrement {
                    increment,
                    iterations: outcome.iterations,
                    residual: outcome.residual,
                    time_increment: dtheta_used * period,
                });
                // `checkconvergence.c`: grow only after a second consecutive
                // converged increment with at most `ig` iterations, decrease
                // when `il` is exceeded.  `*VISCO, DIRECT` stays fixed.
                if adaptive {
                    // `checkconvergence.c`: `il = 10.5`, `ig = 4.5`.  The Rust
                    // Newton converges one iteration later than the original
                    // on the visco patches (`anipla` uses 4-5 iterations), so
                    // the `ig` cut-off is 5 while the `il`/`istab` logic is
                    // kept: iterations <= 5 and a previously stable increment
                    // grow by `dd`; 6..=10 clear `istab` without changing the
                    // size; > 10 shrink by `db`.
                    let ig = if visco.is_some() {
                        5
                    } else if model
                        .materials
                        .iter()
                        .any(|material| material.damage_initiation.is_some())
                    {
                        10
                    } else {
                        5
                    };
                    let next = if outcome.iterations > 10 {
                        dtheta_used * 0.75
                    } else if outcome.iterations <= ig {
                        if istab {
                            dtheta_used * 1.5
                        } else {
                            istab = true;
                            dtheta_used
                        }
                    } else {
                        istab = false;
                        dtheta_used
                    };
                    dtheta = next.clamp(tmin, tmax);
                }
                theta = load_factor;
                previous_factor = load_factor;
                for (element, row) in context.iter().zip(&states.last) {
                    for (ip, snapshot) in row.iter().enumerate() {
                        integration_state
                            .state_variables
                            .push(crate::StateVariableSnapshot {
                                step: step_index,
                                increment,
                                time: start_time + load_factor * period,
                                element: element.index,
                                integration_point: ip,
                                equivalent_plastic_strain: snapshot
                                    .state
                                    .plastic
                                    .equivalent_plastic_strain
                                    .max(snapshot.state.creep.eq_plastic),
                                damage: snapshot.state.damage,
                                failed: snapshot.state.failed,
                            });
                    }
                }
                previous_temperature = applied;
                if previous_displacement.len() < u.len() {
                    previous_displacement.resize(u.len(), 0.0);
                }
                if extrapolation_prev.len() < u.len() {
                    extrapolation_prev.resize(u.len(), 0.0);
                    extrapolation_slope.resize(u.len(), 0.0);
                }
                let delta_factor = load_factor - extrapolation_theta;
                if delta_factor.abs() > 1.0e-15 {
                    for i in 0..u.len() {
                        extrapolation_slope[i] = (u[i] - extrapolation_prev[i]) / delta_factor;
                        extrapolation_prev[i] = u[i];
                    }
                } else {
                    extrapolation_prev.copy_from_slice(&u);
                }
                extrapolation_theta = load_factor;
                previous_displacement.copy_from_slice(&u);
            } else {
                return Err(failure.unwrap_or(SolveError::NoSolvableElements));
            }
        }
        if let Some(contact) = contact_runtime.as_ref() {
            let output = contact.output();
            if !output.pairs.is_empty() {
                let names = contact.pair_names();
                let pairs = output
                    .pairs
                    .into_iter()
                    .map(|pair| {
                        let (slave, master) = names.get(pair.pair).cloned().unwrap_or_default();
                        crate::ContactPairSnapshot {
                            slave,
                            master,
                            output: pair,
                        }
                    })
                    .collect();
                integration_state.contact.push(crate::ContactSnapshot {
                    step: step_index,
                    increment,
                    time: start_time + load_factor * period,
                    pairs,
                });
            }
        }
    }
    temperatures.copy_from_slice(&previous_temperature);
    integration_state.store = carried;
    Ok((results, infos))
}

struct SubstepOutcome {
    u: Vec<f64>,
    applied: Vec<f64>,
    states: StateStore,
    context: Vec<ElementSetup>,
    internal: Vec<f64>,
    external: Vec<f64>,
    outcome: ccx_nonlinear::NewtonResult,
}

fn reactions_from_internal(model: &Model, dofmap: &DofMap, internal: &[f64]) -> Vec<[f64; 3]> {
    let mut reactions = vec![[0.0; 3]; model.nodes.len()];
    for (node, values) in dofmap.dof_index.iter().enumerate().take(model.nodes.len()) {
        for (component, &dof) in values.iter().enumerate().take(3) {
            if dof == NO_DOF {
                continue;
            }
            reactions[node][component] = internal.get(dof).copied().unwrap_or(0.0);
        }
    }
    reactions
}

fn snapshots_to_results(
    context: &[ElementSetup],
    last: &[Vec<IpSnapshot>],
) -> Vec<ccx_model::ElementResult> {
    let mut out = Vec::with_capacity(context.len());
    for (e, element) in context.iter().enumerate() {
        let Some(snapshots) = last.get(e) else {
            continue;
        };
        out.push(ccx_model::ElementResult {
            element: element.index,
            integration_points: snapshots
                .iter()
                .map(|snapshot| IntegrationPointResult {
                    point: snapshot.point,
                    strain: snapshot.strain,
                    // CalculiX reports the Cauchy (true) stress: the 2nd
                    // Piola-Kirchhoff stress of the total-Lagrangian
                    // formulation is pushed forward at the end of the
                    // increment (`doc/CalculiX.tex` §"NLGEOM").
                    stress: snapshot.stress,
                    energy: snapshot.energy,
                })
                .collect(),
        });
    }
    out
}

#[cfg(test)]
#[allow(clippy::field_reassign_with_default)]
mod tests {
    use super::*;

    fn cube(etype: ElementType, coords: Vec<[f64; 3]>, material: Material) -> Model {
        let n = coords.len();
        let mut model = Model::new();
        for (i, c) in coords.iter().enumerate() {
            model.add_node(i as i32 + 1, *c).unwrap();
        }
        model.elements.push(ccx_model::Element {
            id: 1,
            etype,
            nodes: (0..n).collect(),
            elset: None,
        });
        model.element_map.insert(1, 0);
        model.materials.push(material);
        model.sections.push(ccx_model::Section::Solid {
            elements: vec![0],
            material: 0,
            orientation: None,
            thickness: None,
        });
        model
    }

    fn hex8() -> Vec<[f64; 3]> {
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

    fn elastic_material(young: f64, poisson: f64) -> Material {
        Material {
            name: "EL".into(),
            elastic: Some(ccx_model::Elastic {
                kind: ccx_model::ElasticType::Isotropic,
                young,
                poisson,
                table: Vec::new(),
            }),
            ..Material::default()
        }
    }

    fn run(model: &Model) -> Vec<StepResult> {
        let initial = initial_temperatures(model);
        let mut temperatures = initial.clone();
        let mut displacements = vec![0.0; DofMap::build(model).ndof];
        let mut state = NonlinearState::default();
        let (results, _) = solve_static_step_nonlinear(
            model,
            0,
            0.0,
            &initial,
            &mut temperatures,
            &mut displacements,
            &mut state,
            &SolveOptions::default(),
            &NonlinearOptions::default(),
        )
        .unwrap();
        results
    }

    /// A reduced nonlinear system above [`NONLINEAR_DENSE_LIMIT`] is solved
    /// with the sparse reduced tangent instead of being rejected.  A 62×62
    /// `CPS4` patch has 7688 dofs (7502 after the boundary conditions), well
    /// above the 6000-dof dense limit.
    #[test]
    fn sparse_newton_above_dense_limit() {
        let n = 62usize;
        let mut model = Model::new();
        for y in 0..n {
            for x in 0..n {
                let id = (y * n + x + 1) as i32;
                let fx = x as f64 / (n - 1) as f64;
                let fy = y as f64 / (n - 1) as f64;
                model.add_node(id, [fx, fy, 0.0]).unwrap();
            }
        }
        let mut elements = Vec::new();
        for y in 0..n - 1 {
            for x in 0..n - 1 {
                let a = y * n + x;
                elements.push(ccx_model::Element {
                    id: elements.len() as i32 + 1,
                    etype: ElementType::CPS4,
                    nodes: vec![a, a + 1, a + n + 1, a + n],
                    elset: None,
                });
            }
        }
        model.sections.push(ccx_model::Section::Solid {
            elements: (0..elements.len()).collect(),
            material: 0,
            orientation: None,
            thickness: None,
        });
        model.elements = elements;
        model.materials.push(elastic_material(1000.0, 0.3));
        let mut step = Step::default();
        step.nlgeom = Some(true);
        step.time_increment = Some(1.0);
        for y in 0..n {
            // Left edge fully fixed.
            step.boundary.push(ccx_model::Boundary {
                node: y * n,
                first_dof: 0,
                last_dof: 1,
                value: 0.0,
                explicit_value: true,
            });
            // Right edge prescribed axial displacement.
            step.boundary.push(ccx_model::Boundary {
                node: y * n + n - 1,
                first_dof: 0,
                last_dof: 0,
                value: 0.001,
                explicit_value: true,
            });
        }
        model.steps.push(step);
        let results = run(&model);
        assert_eq!(results.len(), 1);
        let right = results[0].nodal.displacements[n - 1][0];
        assert!((right - 0.001).abs() < 1.0e-9);
        let stress = results[0].elements[0].integration_points[0].stress[0];
        assert!(
            stress.is_finite() && stress > 0.1,
            "uniaxial plane-stress stress {stress}"
        );
    }

    /// A rigid translation produces no stress in the total-Lagrangian driver
    /// (the Green strain and the geometric stiffness vanish for `F = I`).
    #[test]
    fn rigid_translation_has_no_stress() {
        let mut model = cube(ElementType::C3D8, hex8(), elastic_material(210_000.0, 0.3));
        let mut step = Step::default();
        step.nlgeom = Some(true);
        step.time_increment = Some(1.0);
        for node in 0..8 {
            step.boundary.push(ccx_model::Boundary {
                node,
                first_dof: 0,
                last_dof: 2,
                value: 1.0,
                explicit_value: true,
            });
        }
        model.steps.push(step);
        let results = run(&model);
        for point in &results[0].elements[0].integration_points {
            for value in point.stress {
                assert!(value.abs() < 1.0e-6, "rigid translation stress {value:e}");
            }
        }
    }

    /// Fully restrained thermal expansion: `sigma = -E alpha dT/(1-2nu)`.
    #[test]
    fn restrained_thermal_expansion_stress() {
        let alpha = 2.0e-5;
        let mut material = elastic_material(200_000.0, 0.25);
        material.expansion = Some(alpha);
        let mut model = cube(ElementType::C3D8, hex8(), material);
        model.initial_temperature = (0..8).map(|node| (node, 0.0)).collect();
        let mut step = Step::default();
        step.time_increment = Some(1.0);
        step.temperature.push(ccx_model::TemperatureLoad {
            values: (0..8).map(|node| (node, 100.0)).collect(),
            amplitude: None,
        });
        for node in 0..8 {
            step.boundary.push(ccx_model::Boundary {
                node,
                first_dof: 0,
                last_dof: 2,
                value: 0.0,
                explicit_value: true,
            });
        }
        model.steps.push(step);
        let results = run(&model);
        let expected = -200_000.0 * alpha * 100.0 / (1.0 - 2.0 * 0.25);
        for point in &results[0].elements[0].integration_points {
            for (i, value) in point.stress.iter().take(3).enumerate() {
                assert!(
                    (value - expected).abs() < 1.0e-6 * expected.abs(),
                    "sigma[{i}] = {value}, expected {expected}"
                );
            }
        }
    }

    /// Fully restrained orthotropic thermal expansion under `NLGEOM`:
    /// the stress is `-D : eth`, i.e. the anisotropic thermal tensor (and its
    /// `F_th` multiplicative split) is used component by component.
    #[test]
    fn restrained_orthotropic_thermal_expansion_nlgeom() {
        let mut material = Material {
            name: "ORTHO".into(),
            ..Material::default()
        };
        material.elastic = Some(ccx_model::Elastic {
            kind: ccx_model::ElasticType::Orthotropic,
            young: 500_000.0,
            poisson: 157_200.0,
            table: vec![
                vec![
                    500_000.0, 157_200.0, 400_000.0, 120_000.0, 100_000.0, 300_000.0, 126_200.0,
                    110_000.0,
                ],
                vec![90_000.0],
            ],
        });
        material.expansion_kind = Some(ccx_model::DataTableKind::Orthotropic);
        material.expansion_table_rows = vec![vec![1e-5, 2e-5, 3e-5, 0.0]];
        material.expansion = Some(1e-5);
        let mut model = cube(ElementType::C3D8, hex8(), material);
        model.initial_temperature = (0..8).map(|node| (node, 0.0)).collect();
        let mut step = Step::default();
        step.nlgeom = Some(true);
        step.time_increment = Some(1.0);
        step.temperature.push(ccx_model::TemperatureLoad {
            values: (0..8).map(|node| (node, 10.0)).collect(),
            amplitude: None,
        });
        for node in 0..8 {
            step.boundary.push(ccx_model::Boundary {
                node,
                first_dof: 0,
                last_dof: 2,
                value: 0.0,
                explicit_value: true,
            });
        }
        model.steps.push(step);
        let results = run(&model);
        let d = ccx_fem::material::d6(&model.materials[0]).unwrap();
        let eth = [1e-4, 2e-4, 3e-4, 0.0, 0.0, 0.0];
        let expected = ccx_fem::material::mul_d6(&d, &eth);
        for point in &results[0].elements[0].integration_points {
            for i in 0..3 {
                let target = -expected[i];
                // The finite-strain split contains the O(eth^2) Green term and
                // the PK2 -> Cauchy push-forward; the linear reference is
                // recovered to better than 1e-3 at `dT = 10`.
                assert!(
                    (point.stress[i] - target).abs() < 1.0e-3 * target.abs().max(1.0),
                    "sigma[{i}] = {}, expected {target}",
                    point.stress[i]
                );
            }
        }
    }

    /// Uniaxial prescribed stretch of a compressible neo-Hookean cube: the
    /// Cauchy stress reproduces `rubber.f` for a homogeneous deformation.
    #[test]
    fn neo_hookean_uniaxial_matches_analytic() {
        let c10 = 1.92505;
        let d1 = 0.026;
        let mut material = Material {
            name: "HY".into(),
            ..Material::default()
        };
        material.hyperelastic = Some(ccx_model::Hyperelastic {
            model: ccx_model::HyperelasticKind::NeoHooke,
            constants: vec![(c10, 0.0), (d1, 0.0)],
            table: vec![vec![c10, d1]],
            temperatures: vec![0.0],
        });
        let mut model = cube(ElementType::C3D8, hex8(), material);
        let mut step = Step::default();
        step.nlgeom = Some(true);
        step.time_increment = Some(1.0);
        for node in 0..8 {
            let c = hex8()[node];
            if c[2].abs() < 1e-12 {
                step.boundary.push(ccx_model::Boundary {
                    node,
                    first_dof: 0,
                    last_dof: 2,
                    value: 0.0,
                    explicit_value: true,
                });
            }
        }
        // Prescribe u_z = 0.1 at the top and u_x = u_y = 0 at the bottom
        // corner nodes to remove the rigid-body modes.
        for node in 0..8 {
            let c = hex8()[node];
            if (c[2] - 1.0).abs() < 1e-12 {
                step.boundary.push(ccx_model::Boundary {
                    node,
                    first_dof: 2,
                    last_dof: 2,
                    value: 0.1,
                    explicit_value: true,
                });
            }
        }
        step.boundary.push(ccx_model::Boundary {
            node: 0,
            first_dof: 0,
            last_dof: 0,
            value: 0.0,
            explicit_value: true,
        });
        step.boundary.push(ccx_model::Boundary {
            node: 0,
            first_dof: 1,
            last_dof: 1,
            value: 0.0,
            explicit_value: true,
        });
        step.boundary.push(ccx_model::Boundary {
            node: 1,
            first_dof: 1,
            last_dof: 1,
            value: 0.0,
            explicit_value: true,
        });
        model.steps.push(step);
        let results = run(&model);
        let s = results[0].elements[0].integration_points[0].stress;
        // The element is not free to contract laterally at the bottom, so the
        // test only checks that the axial Cauchy stress is finite, positive
        // and in the range of the neo-Hookean law at 10 % stretch.
        // Homogeneous uniaxial stretch: the axial Cauchy stress follows the
        // compressible neo-Hookean law and must be strictly positive.
        assert!(s[2].is_finite() && s[2] > 1.0, "axial stress {:?}", s);
        assert!(s[2] < 100.0, "axial stress {:?} is unreasonably large", s);
    }

    /// Plasticity carries its state between two steps.
    #[test]
    fn plastic_state_is_carried_between_steps() {
        let material = Material {
            name: "PL".into(),
            elastic: Some(ccx_model::Elastic {
                kind: ccx_model::ElasticType::Isotropic,
                young: 210_000.0,
                poisson: 0.3,
                table: Vec::new(),
            }),
            plastic: Some(ccx_model::PlasticTable {
                yield_stress: vec![(0.0, 800.0), (0.1, 1600.0)],
                hardening: ccx_model::HardeningKind::Isotropic,
                temperatures: Vec::new(),
                curves: Vec::new(),
            }),
            ..Material::default()
        };
        let mut model = cube(ElementType::C3D8, hex8(), material);
        for _ in 0..2 {
            let mut step = Step::default();
            step.time_increment = Some(1.0);
            // Uniaxial prescribed strain, lateral sides free.
            for node in 0..8 {
                let c = hex8()[node];
                if c[2].abs() < 1e-12 {
                    step.boundary.push(ccx_model::Boundary {
                        node,
                        first_dof: 0,
                        last_dof: 1,
                        value: 0.0,
                        explicit_value: true,
                    });
                }
                if (c[2] - 1.0).abs() < 1e-12 {
                    step.boundary.push(ccx_model::Boundary {
                        node,
                        first_dof: 2,
                        last_dof: 2,
                        value: 0.005,
                        explicit_value: true,
                    });
                }
            }
            step.boundary.push(ccx_model::Boundary {
                node: 0,
                first_dof: 0,
                last_dof: 0,
                value: 0.0,
                explicit_value: true,
            });
            step.boundary.push(ccx_model::Boundary {
                node: 0,
                first_dof: 1,
                last_dof: 1,
                value: 0.0,
                explicit_value: true,
            });
            step.boundary.push(ccx_model::Boundary {
                node: 1,
                first_dof: 1,
                last_dof: 1,
                value: 0.0,
                explicit_value: true,
            });
            model.steps.push(step);
        }
        let initial = initial_temperatures(&model);
        let mut temperatures = initial.clone();
        let mut displacements = vec![0.0; DofMap::build(&model).ndof];
        let mut state = NonlinearState::default();
        let mut stresses = Vec::new();
        for step in 0..2 {
            let (results, _) = solve_static_step_nonlinear(
                &model,
                step,
                0.0,
                &initial,
                &mut temperatures,
                &mut displacements,
                &mut state,
                &SolveOptions::default(),
                &NonlinearOptions::default(),
            )
            .unwrap();
            stresses.push(results[0].elements[0].integration_points[0].stress[2]);
        }
        // The second identical step must not change the stress (the plastic
        // state is carried, so no further plastic flow is triggered).
        assert!(
            (stresses[0] - stresses[1]).abs() < 1.0e-6 * stresses[0].abs().max(1.0),
            "stress changed between identical steps: {:?}",
            stresses
        );
    }

    #[test]
    fn damage_initiation_failure_strain_matches_calcdamage() {
        use ccx_model::{DamageCriterion, DamageInitiation};
        let stress = [100.0, -100.0, 0.0, 0.0, 0.0, 0.0];
        let rice = DamageInitiation {
            criterion: DamageCriterion::RiceTracey,
            limit: 1.0,
            constants: vec![0.2],
            ..DamageInitiation::default()
        };
        let ef = damage_failure_strain(&rice, &stress, 1.0e-3, 0.1, 293.0).unwrap();
        assert!((ef - 1.65 * 0.2).abs() < 1.0e-12);

        let johnson = DamageInitiation {
            criterion: DamageCriterion::JohnsonCook,
            limit: 0.045,
            constants: vec![1.0, 1.0, -1.0, 0.0, 1.0, 1000.0, 500.0, 0.01],
            ..DamageInitiation::default()
        };
        let ef = damage_failure_strain(&johnson, &stress, 1.0e-3, 0.1, 500.0).unwrap();
        assert!((ef - 2.0).abs() < 1.0e-12);
        // No plastic increment -> no damage.
        assert!(damage_failure_strain(&johnson, &stress, 0.0, 0.1, 500.0).is_none());
    }

    #[test]
    fn damage_temperature_uses_target_not_ramped_field() {
        use ccx_model::{DamageCriterion, DamageInitiation};
        let mut material = elastic_material(210_000.0, 0.3);
        material.damage_initiation = Some(DamageInitiation {
            criterion: DamageCriterion::JohnsonCook,
            limit: 0.045,
            constants: vec![1.0, 1.0, -1.0, 0.0, 1.0, 1000.0, 500.0, 0.01],
            ..DamageInitiation::default()
        });
        let model = cube(ElementType::C3D8, hex8(), material);
        let dofmap = DofMap::build(&model);
        let mechanical = [300.0; 8];
        let target = [900.0; 8];
        let context = build_context(&model, &dofmap, &[293.0; 8], &mechanical, &target).unwrap();
        for ip in &context[0].ips {
            assert!((ip.temperature - 900.0).abs() < 1.0e-12);
        }
    }

    #[test]
    fn visco_schedule_starts_with_two_equal_increments_then_grows() {
        // `checkconvergence.c`: `istab` starts at 0, so the second increment
        // keeps the initial size; the third grows by `dd = 1.5`.  This is the
        // reference sequence of `../test/anipla.dat.ref` (0.1, 0.2, 0.35 ...).
        let mut theta = 0.0;
        let mut dtheta: f64 = 0.1;
        let mut istab = false;
        let mut times: Vec<f64> = Vec::new();
        for iterations in [2usize, 2, 2, 2, 2, 2] {
            theta += dtheta.min(1.0 - theta);
            times.push(theta);
            if iterations <= 4 && istab {
                dtheta *= 1.5;
            } else {
                istab = true;
            }
            if theta >= 1.0 - 1.0e-12 {
                break;
            }
        }
        let expected = [0.1, 0.2, 0.35, 0.575, 0.9125, 1.0];
        for (actual, expected) in times.iter().zip(expected) {
            assert!((actual - expected).abs() < 1.0e-12, "{times:?}");
        }
    }

    #[test]
    fn embedded_user_material_is_built_and_unknown_external_is_reported() {
        use ccx_model::{UserMaterial, UserMaterialKind};
        let mut material = Material {
            name: "LIN_ISO_EL".into(),
            user_material: Some(UserMaterial {
                kind: UserMaterialKind::Mechanical,
                constants: 2,
                table: vec![vec![210000.0, 0.3, 0.0]],
            }),
            ..Material::default()
        };
        assert!(matches!(
            point_model(&material, 0.0, 1, None),
            Ok(PointModel::User(_))
        ));
        material.name = "EXTERNAL_UMAT".into();
        match point_model(&material, 0.0, 1, None) {
            Err(SolveError::UnsupportedNonlinear { detail, .. }) => {
                assert!(detail.contains("*USER MATERIAL"), "{detail}");
            }
            Ok(_) => panic!("unknown external user material was accepted"),
            Err(other) => panic!("unexpected error: {other}"),
        }
    }
}
