//! Coupled temperature–displacement element routines
//! (`*COUPLED TEMPERATURE-DISPLACEMENT`, `../src/couptempdisps.f`).
//!
//! CalculiX solves a coupled thermomechanical step with an iterative
//! staggered scheme: in every increment the mechanical and the thermal
//! equations are solved alternately until both converge. The documentation
//! of `*COUPLED TEMPERATURE-DISPLACEMENT` (`../doc/CalculiX.tex`, lines
//! 21202-21211) states it explicitly:
//!
//! > The coupling is not done on matrix level, i.e. the left hand side
//! > matrix of the equation system does not contain any coupling terms. The
//! > coupling is rather done by an update of the boundary conditions after
//! > each iteration. [...] the influence of the temperature on the
//! > displacements is calculated through the thermal expansion, the effect
//! > of the displacements on the temperature is limited to radiation
//! > effects.
//!
//! The thermal element matrices (conduction, capacity, film, radiation,
//! surface/body flux) are the ones of the crate root; this module supplies
//! the part of the coupling that `ccx-fem` does not have: the consistent
//! mechanical load vector of thermal expansion and its derivative with
//! respect to the nodal temperatures.
//!
//! Thermal strain
//! --------------
//! Reproduced from `../src/materialdata_me.f` lines 246-340 and
//! `../src/e_c3d.f` lines 743-787: at every integration point the initial
//! temperature `t0` and the current temperature `t1` are interpolated from
//! the nodal fields (`t0` = `*INITIAL CONDITIONS, TYPE=TEMPERATURE`, `t1` =
//! the current thermal solution). With `alpha(T)` the `*EXPANSION` table
//! (piecewise linear, clamped outside the table) the thermal strain is
//!
//! ```text
//! eps_th(T1) = alpha(T1) (T1 - T_ref) - alpha(T0)(T0 - T_ref)
//! ```
//!
//! evaluated by [`ccx_fem::material::thermal_strain`] with `T_ref = 0`
//! (`*EXPANSION, ZERO=` is not stored by `ccx_model::Material`; see the
//! crate report). For an isotropic material `eps_th = [e, e, e, 0, 0, 0]`.
//!
//! Consistent load vector
//! ----------------------
//! The linear elastic equilibrium is `K u = f_ext + f_th` with
//!
//! ```text
//! f_th[(a,i)] = integral B[(a,i)]^T D eps_th(T1, T0) dV
//! ```
//!
//! where `D` is the elasticity matrix at the integration-point temperature
//! `t1` (`materialdata_me.f` evaluates the `*ELASTIC` table at `t1l`).
//! [`thermal_expansion_vector`] returns this vector in the node-major layout
//! of the mechanical element (`3` dofs per node for solids, `2` for plane
//! and axisymmetric elements):
//!
//! * solids (`C3D*`): full 6x6 `D` and 6-row `B`;
//! * plane stress (`CPS*`): condensed 3x3 `D`
//!   (`ccx_fem::material::plane_stress_d3`), in-plane `B`;
//! * plane strain (`CPE*`): in-plane 3x3 block of `D` plus the `zz` column
//!   times `eps_th_zz` (the lateral strain is zero but the thermal strain in
//!   that direction is not);
//! * axisymmetric (`CAX*`): strains `[rr, zz, theta_theta, gamma_rz]`, `B`
//!   contains the hoop term `N_a / r` (`r = sum N_a r_a`), and the `2 pi r`
//!   volume weight of the heat routines.
//!
//! `C[a, b] = d f_th[a] / d T_b` is the tangent coupling matrix returned by
//! [`thermal_expansion_coupling`] (`ndof x nnode`, row-major). The staggered
//! scheme of CalculiX does not need it (it re-evaluates `f_th` with the
//! updated temperature); it is provided for a monolithic Newton or a
//! sensitivity pass. It holds the elasticity matrix fixed at `t1` (exact for
//! temperature-independent `*ELASTIC`); the expansion derivative is a
//! central difference of `thermal_strain` with `h = 1e-6 max(1, |t1|)`.
//!
//! Hook for the solver (`ccx-solver`)
//! ----------------------------------
//! For a `Procedure::CoupledTemperatureDisplacement` step the solver must
//! repeat the following stagger inside every increment until the temperature
//! and displacement changes are below tolerance (CalculiX `nonlingeo.c`,
//! `ithermal == 3`):
//!
//! 1. **thermal solve**: assemble `conductivity_matrix`, `capacity_matrix`
//!    (transient only), `flux_vector`, `body_flux_vector`, `film_matrix` /
//!    `film_vector`, `radiation_matrix_at` / `radiation_vector` and, for
//!    contact pairs, `gap_conductance_interface`; solve for the nodal
//!    temperatures `T`. This is the regular `ccx-heat` driver plus the gap
//!    interface matrix.
//! 2. **mechanical solve**: `K_u u = f_ext + thermal_expansion_vector(ctx, T0, T)`
//!    with `ccx_fem::element_stiffness`; `ccx-solver::nonlinear` already
//!    computes `ccx_fem::material::thermal_strain` in its constitutive
//!    update, so its mechanical residual contains the expansion term once
//!    its `temperatures` slice is overwritten with the result of step 1.
//! 3. alternate 1-2 until convergence; a steady step
//!    (`Step::coupled.steady`) does not form `capacity_matrix`.
//!
//! The parser records `Step::coupled` ([`ccx_model::CoupledOptions`]) but
//! `ccx-solver` currently rejects the procedure with
//! `UnsupportedProcedure`; wiring the stagger above and allowing it in the
//! regression classifier is the remaining solver-side work. Membranes
//! (`M3D*`/`M2D*`) are not accepted here (their mechanical formulation lives
//! in `ccx-elements2::membrane` and needs the local surface frame).
//!
//! Example
//! -------
//! Free thermal expansion of a unit cube (`C3D8`, `alpha = 1e-5`, `dT = 100`):
//!
//! ```
//! use ccx_model::{Elastic, ElasticType, ElementType, Material};
//! use ccx_thermal::{CoupledContext, thermal_expansion_vector, thermal_expansion_coupling};
//!
//! let mut material = Material { name: "EL".into(), ..Material::default() };
//! material.elastic = Some(Elastic {
//!     kind: ElasticType::Isotropic,
//!     young: 210_000.0,
//!     poisson: 0.3,
//!     table: Vec::new(),
//! });
//! material.expansion = Some(1.0e-5);
//!
//! let coords = [
//!     [0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0],
//!     [0.0, 0.0, 1.0], [1.0, 0.0, 1.0], [1.0, 1.0, 1.0], [0.0, 1.0, 1.0],
//! ];
//! let ctx = CoupledContext::new(ElementType::C3D8, &coords, 1.0, &material);
//! let t0 = [0.0; 8];
//! let t1 = [100.0; 8];
//! let f = thermal_expansion_vector(&ctx, &t0, &t1).unwrap();
//! assert_eq!(f.len(), 24);
//! // Sum of the x-loads on the x = 1 face (nodes 1, 2, 5, 6) is
//! // sigma_th * A with sigma_th = E alpha dT / (1 - 2 nu) = 525.
//! let total_x: f64 = [1usize, 2, 5, 6].iter().map(|&a| f[a * 3]).sum();
//! let sigma_th = 210_000.0 * 1.0e-5 * 100.0 / (1.0 - 2.0 * 0.3);
//! assert!((total_x - sigma_th).abs() < 1e-9);
//! let c = thermal_expansion_coupling(&ctx, &t0, &t1).unwrap();
//! assert_eq!(c.len(), 24 * 8);
//! ```

use ccx_fem::material::{d6_at_oriented, thermal_strain};
use ccx_model::{ElementType, Material, Orientation};

use crate::{
    Dim, ThermalError, check_thickness_value, checked_radius, shape_geometry, volume_samples_for,
};

/// Context of the thermoelastic coupling of one continuum element.
pub struct CoupledContext<'a> {
    /// Element type (`C3D*`, `CPS*`, `CPE*` or `CAX*`).
    pub etype: ElementType,
    /// Node coordinates in element order.
    pub coords: &'a [[f64; 3]],
    /// Thickness of a plane element (ignored for solids and axisymmetric
    /// elements).
    pub thickness: f64,
    /// Material with `*ELASTIC` and `*EXPANSION` data.
    pub material: &'a Material,
    /// Optional material orientation (`*ORIENTATION`).
    pub orientation: Option<&'a Orientation>,
}

impl<'a> CoupledContext<'a> {
    /// Build a context without material orientation.
    pub fn new(
        etype: ElementType,
        coords: &'a [[f64; 3]],
        thickness: f64,
        material: &'a Material,
    ) -> Self {
        Self {
            etype,
            coords,
            thickness,
            material,
            orientation: None,
        }
    }

    /// Add a material orientation.
    pub fn with_orientation(mut self, orientation: &'a Orientation) -> Self {
        self.orientation = Some(orientation);
        self
    }
}

/// Mechanical kinematics of the supported continuum families.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Kinematics {
    Solid,
    PlaneStress,
    PlaneStrain,
    Axisym,
}

impl Kinematics {
    fn from_etype(etype: &ElementType) -> Result<Self, ThermalError> {
        use ElementType::*;
        match etype {
            C3D4 | C3D6 | C3D8 | C3D8R | C3D8I | C3D10 | C3D15 | C3D20 | C3D20R => Ok(Self::Solid),
            CPS3 | CPS4 | CPS4R | CPS6 | CPS8 | CPS8R => Ok(Self::PlaneStress),
            CPE3 | CPE4 | CPE4R | CPE6 | CPE8 | CPE8R => Ok(Self::PlaneStrain),
            CAX3 | CAX4 | CAX4R | CAX6 | CAX8 | CAX8R => Ok(Self::Axisym),
            other => Err(ThermalError::Unsupported(other.clone())),
        }
    }

    fn dofs(self) -> usize {
        match self {
            Self::Solid => 3,
            Self::PlaneStress | Self::PlaneStrain | Self::Axisym => 2,
        }
    }

    fn nstrain(self) -> usize {
        match self {
            Self::Solid => 6,
            Self::PlaneStress | Self::PlaneStrain => 3,
            Self::Axisym => 4,
        }
    }

    /// Indices of the element strain vector in the 6-component CalculiX
    /// order `[xx, yy, zz, xy, xz, yz]`.
    fn strain_map(self) -> &'static [usize] {
        match self {
            Self::Solid => &[0, 1, 2, 3, 4, 5],
            Self::PlaneStress | Self::PlaneStrain => &[0, 1, 3],
            Self::Axisym => &[0, 1, 2, 3],
        }
    }
}

/// Strain-displacement matrix and elasticity matrix of one integration
/// point, in the element's own strain ordering.
struct StrainOperator {
    kinematics: Kinematics,
    /// `b[r][a * dofs + i]`, `nstrain x ndof`.
    b: Vec<Vec<f64>>,
    /// Elasticity matrix `d[r][c]` (`nstrain x nstrain`).
    d: Vec<Vec<f64>>,
    /// Column of `D` multiplying the out-of-plane thermal strain `eps_th_zz`
    /// (plane strain only, zero elsewhere).
    out_of_plane: Vec<f64>,
}

impl StrainOperator {
    fn new(
        kinematics: Kinematics,
        material: &Material,
        orientation: Option<&Orientation>,
        temperature: f64,
        n: &[f64],
        dndx: &[[f64; 3]],
        point: [f64; 3],
    ) -> Result<Self, ThermalError> {
        let nnode = n.len();
        let dofs = kinematics.dofs();
        let ndof = nnode * dofs;
        let nstrain = kinematics.nstrain();
        let mut b = vec![vec![0.0; ndof]; nstrain];
        match kinematics {
            Kinematics::Solid => {
                for (a, d) in dndx.iter().enumerate() {
                    let c = a * 3;
                    let (dx, dy, dz) = (d[0], d[1], d[2]);
                    b[0][c] = dx;
                    b[1][c + 1] = dy;
                    b[2][c + 2] = dz;
                    b[3][c] = dy;
                    b[3][c + 1] = dx;
                    b[4][c] = dz;
                    b[4][c + 2] = dx;
                    b[5][c + 1] = dz;
                    b[5][c + 2] = dy;
                }
            }
            Kinematics::PlaneStress | Kinematics::PlaneStrain => {
                for (a, d) in dndx.iter().enumerate() {
                    let c = a * 2;
                    b[0][c] = d[0];
                    b[1][c + 1] = d[1];
                    b[2][c] = d[1];
                    b[2][c + 1] = d[0];
                }
            }
            Kinematics::Axisym => {
                let r = checked_radius(point[0])?;
                if r <= 0.0 {
                    return Err(ThermalError::Degenerate(format!(
                        "axisymmetric coupled element has an integration point on the axis (r = {r})"
                    )));
                }
                for (a, d) in dndx.iter().enumerate() {
                    let c = a * 2;
                    b[0][c] = d[0];
                    b[1][c + 1] = d[1];
                    b[2][c] = n[a] / r;
                    b[3][c] = d[1];
                    b[3][c + 1] = d[0];
                }
            }
        }

        let full = d6_at_oriented(material, orientation, temperature)?;
        let map = kinematics.strain_map();
        let mut d = vec![vec![0.0; nstrain]; nstrain];
        for (r, &ir) in map.iter().enumerate() {
            for (c, &ic) in map.iter().enumerate() {
                d[r][c] = full[ir][ic];
            }
        }
        let mut out_of_plane = vec![0.0; nstrain];
        if kinematics == Kinematics::PlaneStress {
            // Condense sigma_zz = 0 (same formula as
            // `ccx_fem::material::condense_plane_stress`).
            let dzz = full[2][2];
            if dzz.abs() > f64::MIN_POSITIVE {
                for (r, &ir) in map.iter().enumerate() {
                    for (c, &ic) in map.iter().enumerate() {
                        d[r][c] -= full[ir][2] * full[2][ic] / dzz;
                    }
                }
            }
        } else if kinematics == Kinematics::PlaneStrain {
            for (r, &ir) in map.iter().enumerate() {
                out_of_plane[r] = full[ir][2];
            }
        }
        Ok(Self {
            kinematics,
            b,
            d,
            out_of_plane,
        })
    }

    /// `sigma_th = D eps_th` in the element's strain ordering.
    fn thermal_stress(&self, eth: &[f64; 6]) -> Vec<f64> {
        let map = self.kinematics.strain_map();
        let nstrain = self.kinematics.nstrain();
        let mut sigma = vec![0.0; nstrain];
        for (r, value) in sigma.iter_mut().enumerate() {
            let mut sum = 0.0;
            for (c, &ic) in map.iter().enumerate() {
                sum += self.d[r][c] * eth[ic];
            }
            if self.kinematics == Kinematics::PlaneStrain {
                sum += self.out_of_plane[r] * eth[2];
            }
            *value = sum;
        }
        sigma
    }
}

fn check_temperatures(values: &[f64], nnode: usize) -> Result<(), ThermalError> {
    if values.len() != nnode {
        return Err(ThermalError::TemperatureLength {
            expected: nnode,
            got: values.len(),
        });
    }
    Ok(())
}

fn interpolate(n: &[f64], values: &[f64]) -> f64 {
    n.iter().zip(values).map(|(a, b)| a * b).sum()
}

/// Derivative of the thermal strain with respect to the current temperature
/// `t1` (central difference of `thermal_strain`, `h = 1e-6 max(1, |t1|)`).
fn thermal_strain_rate(
    material: &Material,
    orientation: Option<&Orientation>,
    t0: f64,
    t1: f64,
) -> Result<[f64; 6], ThermalError> {
    let h = 1.0e-6_f64.max(1.0e-6 * t1.abs());
    let plus = thermal_strain(material, t0, t1 + h, orientation)?;
    let minus = thermal_strain(material, t0, t1 - h, orientation)?;
    let mut rate = [0.0; 6];
    for (i, value) in rate.iter_mut().enumerate() {
        *value = (plus[i] - minus[i]) / (2.0 * h);
        if !value.is_finite() {
            return Err(ThermalError::Degenerate(
                "non-finite derivative of the thermal strain".to_string(),
            ));
        }
    }
    Ok(rate)
}

/// Check the coupled context and return `(geometry, kinematics)`.
fn prepare(ctx: &CoupledContext<'_>) -> Result<(crate::Geometry, Kinematics), ThermalError> {
    let kinematics = Kinematics::from_etype(&ctx.etype)?;
    let geometry = shape_geometry(&ctx.etype, ctx.coords)?;
    if matches!(geometry.dim, Dim::D2) {
        check_thickness_value(ctx.thickness)?;
    }
    Ok((geometry, kinematics))
}

/// Consistent mechanical nodal load vector of thermal expansion:
///
/// `f[(a, i)] = integral B[(a, i)]^T D eps_th(t1, t0) dV`
///
/// with `eps_th` the thermal strain between the initial temperature `t0`
/// and the current temperature `t1` at every integration point
/// ([`ccx_fem::material::thermal_strain`], `../src/materialdata_me.f`
/// lines 246-340). The load enters the mechanical equation as a right-hand
/// side term, `K u = f_ext + f`.
///
/// `initial_temperatures` and `temperatures` hold the nodal fields in
/// element order. The result is node-major: `3` dofs per node for solids,
/// `2` for plane and axisymmetric elements (`[u_x, u_y]`, or `[u_r, u_z]`).
pub fn thermal_expansion_vector(
    ctx: &CoupledContext<'_>,
    initial_temperatures: &[f64],
    temperatures: &[f64],
) -> Result<Vec<f64>, ThermalError> {
    let (geometry, kinematics) = prepare(ctx)?;
    let nnode = geometry.shape.nnode();
    check_temperatures(initial_temperatures, nnode)?;
    check_temperatures(temperatures, nnode)?;
    let samples = volume_samples_for(&ctx.etype, ctx.coords, ctx.thickness, &geometry, false)?;
    let dofs = kinematics.dofs();
    let ndof = nnode * dofs;
    let mut f = vec![0.0; ndof];
    for s in &samples {
        let t0 = interpolate(&s.n, initial_temperatures);
        let t1 = interpolate(&s.n, temperatures);
        let eth = thermal_strain(ctx.material, t0, t1, ctx.orientation)?;
        let op = StrainOperator::new(
            kinematics,
            ctx.material,
            ctx.orientation,
            t1,
            &s.n,
            &s.dndx,
            s.point,
        )?;
        let sigma = op.thermal_stress(&eth);
        for (r, row) in op.b.iter().enumerate() {
            let factor = s.weight * sigma[r];
            for (i, value) in row.iter().enumerate() {
                f[i] += factor * value;
            }
        }
    }
    Ok(f)
}

/// Derivative of [`thermal_expansion_vector`] with respect to the current
/// nodal temperatures:
///
/// `C[i * nnode + b] = d f[i] / d T_b = integral B_i^T D (d eps_th / d T) N_b dV`
///
/// with the nodes and the mechanical dofs in the same node-major order as
/// the load vector. `ndof x nnode`, row-major. The elasticity matrix is held
/// fixed at the integration-point temperature `t1` (see the module
/// documentation).
pub fn thermal_expansion_coupling(
    ctx: &CoupledContext<'_>,
    initial_temperatures: &[f64],
    temperatures: &[f64],
) -> Result<Vec<f64>, ThermalError> {
    let (geometry, kinematics) = prepare(ctx)?;
    let nnode = geometry.shape.nnode();
    check_temperatures(initial_temperatures, nnode)?;
    check_temperatures(temperatures, nnode)?;
    let samples = volume_samples_for(&ctx.etype, ctx.coords, ctx.thickness, &geometry, false)?;
    let dofs = kinematics.dofs();
    let ndof = nnode * dofs;
    let mut coupling = vec![0.0; ndof * nnode];
    for s in &samples {
        let t0 = interpolate(&s.n, initial_temperatures);
        let t1 = interpolate(&s.n, temperatures);
        let rate = thermal_strain_rate(ctx.material, ctx.orientation, t0, t1)?;
        let op = StrainOperator::new(
            kinematics,
            ctx.material,
            ctx.orientation,
            t1,
            &s.n,
            &s.dndx,
            s.point,
        )?;
        let dsigma = op.thermal_stress(&rate);
        for (r, row) in op.b.iter().enumerate() {
            let base = s.weight * dsigma[r];
            if base == 0.0 {
                continue;
            }
            for (i, value) in row.iter().enumerate() {
                if *value == 0.0 {
                    continue;
                }
                let factor = base * value;
                for (b, nb) in s.n.iter().enumerate() {
                    coupling[i * nnode + b] += factor * nb;
                }
            }
        }
    }
    Ok(coupling)
}
