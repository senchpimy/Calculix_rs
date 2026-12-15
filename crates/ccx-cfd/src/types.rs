//! Public data types of the CFD solver.
//!
//! The degrees of freedom and the node-major `[vx, vy, vz, p]` layout follow
//! the CalculiX fluid element (`F3D8`, `src/e_c3d_vlhs.f`) and
//! [`ccx_fluid`].

use ccx_model::ElementType;

use crate::error::CfdError;

/// Thermophysical properties of an incompressible (Newtonian) fluid.
///
/// `density` is the mass density `rho` and `viscosity` the *dynamic*
/// viscosity `mu` (CalculiX `*FLUID CONSTANTS` first entry), both in a
/// consistent unit system.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CfdProperties {
    /// Mass density `rho`.
    pub density: f64,
    /// Dynamic viscosity `mu`.
    pub viscosity: f64,
}

/// Thermal properties for the energy equation.
///
/// The steady energy equation solved by [`crate::solve_steady_advanced`] is
/// the non-conservative total-enthalpy form of `src/e_c3d_v1rhs.f`:
///
/// ```text
///   u . grad(rho cp T + rho |u|^2 / 2 + p) = div(k grad T) + div(t . u),
///   t = mu (grad u + grad u^T)
/// ```
///
/// i.e. the convective flux uses `vcon(0) + p` (the `enthalpy` sum of that
/// routine) and the stress-work term is `t . u`.  With `div u = 0` and
/// constant `rho` it reduces to the incompressible energy equation plus the
/// pressure/kinetic work that raises the `couette5` hot spot.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CfdThermal {
    /// Thermal conductivity `k` (`*CONDUCTIVITY`, isotropic value).
    pub conductivity: f64,
    /// Specific heat at constant pressure `cp` (`*FLUID CONSTANTS`, second
    /// entry).  It only enters transient runs and the convective flux; the
    /// steady Couette reference is independent of it.
    pub specific_heat: f64,
    /// Temperature used as initial guess for the free nodes.
    pub reference_temperature: f64,
}

impl Default for CfdThermal {
    fn default() -> Self {
        Self {
            conductivity: 1.0,
            specific_heat: 1.0,
            reference_temperature: 0.0,
        }
    }
}

/// Unstructured finite element mesh for the CFD solver.
///
/// Node indices are 0-based positions into [`CfdMesh::coords`]; element
/// indices are 0-based positions into [`CfdMesh::etypes`] and
/// [`CfdMesh::connectivity`].
///
/// Supported element types are the CalculiX fluid elements `F3D8`, `F3D8R`,
/// `F3D4` and `F3D6` (plus their structural aliases `C3D8`, `C3D8R`,
/// `C3D8I`, `C3D4`, `C3D6`), and the plane elements `CPS4`/`CPE4` (and the
/// reduced variants) and `CPS3`/`CPE3`, which are interpreted as one layer of
/// planar fluid of thickness [`CfdMesh::thickness`] (the out-of-plane
/// velocity is constrained to zero).  CalculiX itself has no 2D fluid
/// element; the plane elements are a convenience for the textbook benchmarks
/// and use exactly the same weak form with the thickness folded into the
/// volume integrals.
#[derive(Debug, Clone, Default)]
pub struct CfdMesh {
    /// Element types, one per element.
    pub etypes: Vec<ElementType>,
    /// Element connectivity, one node list per element (0-based).
    pub connectivity: Vec<Vec<usize>>,
    /// Nodal coordinates.
    pub coords: Vec<[f64; 3]>,
    /// Thickness of the planar (`CPS*`/`CPE*`) elements, one per element.
    ///
    /// May be empty, in which case a unit thickness is used.  It is ignored
    /// for three-dimensional elements.
    pub thickness: Vec<f64>,
}

/// A Dirichlet boundary condition.
#[derive(Debug, Clone, PartialEq)]
pub enum CfdBc {
    /// Prescribe all three velocity components at the given nodes.
    Velocity {
        /// Node indices.
        nodes: Vec<usize>,
        /// Prescribed velocity.
        value: [f64; 3],
    },
    /// Prescribe one velocity component, leaving the others free.
    ///
    /// This is the form used by the CalculiX decks (`Nin,1,1,1.` contains
    /// only the x component; the y component is fixed separately).  It is
    /// additive to [`CfdBc::Velocity`].
    VelocityComponent {
        /// Node indices.
        nodes: Vec<usize>,
        /// Velocity component (0 = x, 1 = y, 2 = z).
        component: usize,
        /// Prescribed value.
        value: f64,
    },
    /// Prescribe all three velocity components in a local coordinate frame
    /// (`*TRANSFORM` of the CalculiX decks).
    ///
    /// `value` is expressed in the local frame and rotated to global
    /// coordinates node by node using [`CfdLocalFrame`].  The frame
    /// convention is the one of `src/transformatrix.f`.
    LocalVelocity {
        /// Node indices.
        nodes: Vec<usize>,
        /// Local coordinate frame.
        frame: CfdLocalFrame,
        /// Prescribed local velocity `[u_1, u_2, u_3]`.
        value: [f64; 3],
    },
    /// Prescribe one velocity component in a local coordinate frame
    /// (`*TRANSFORM` with a single local dof, e.g. `Nwallin,2,2,2.` for the
    /// tangential velocity of an annulus).
    ///
    /// The constraint `e_c . u = value` is enforced as a linear relation
    /// between the global velocity components at each node (or as a Dirichlet
    /// value when the three local components together fix the vector).
    LocalVelocityComponent {
        /// Node indices.
        nodes: Vec<usize>,
        /// Local coordinate frame.
        frame: CfdLocalFrame,
        /// Local velocity component (0 = local axis 1, 1 = axis 2, 2 =
        /// axis 3).
        component: usize,
        /// Prescribed local component value.
        value: f64,
    },
    /// Prescribe the static pressure at the given nodes.
    ///
    /// At least one node must be prescribed: it removes the constant-pressure
    /// null space of the pressure Poisson equation.  In a pressure-driven
    /// flow the inlet and outlet are usually both prescribed.  Pressure and
    /// temperature are scalars, invariant under `*TRANSFORM`, so
    /// [`CfdBc::Pressure`] and [`CfdBc::Temperature`] are used unchanged for
    /// transformed nodes.
    Pressure {
        /// Node indices.
        nodes: Vec<usize>,
        /// Prescribed pressure.
        value: f64,
    },
    /// No-slip wall: all three velocity components are set to zero.
    Wall {
        /// Node indices.
        nodes: Vec<usize>,
    },
    /// Prescribe the static temperature at the given nodes.
    ///
    /// Requires [`CfdThermal`] data for the energy equation.  When no
    /// thermal data is supplied the values are only used to initialise the
    /// reported temperature field.
    Temperature {
        /// Node indices.
        nodes: Vec<usize>,
        /// Prescribed temperature.
        value: f64,
    },
    /// Prescribed surface heat flux (into the fluid) on the boundary faces
    /// whose nodes are all contained in `nodes`.
    ///
    /// This is the `*DFLUX` convention of `src/dflux.f` (positive into the
    /// body) restricted to a constant flux.
    HeatFlux {
        /// Node indices defining one or more boundary faces.
        nodes: Vec<usize>,
        /// Heat flux per unit area.
        value: f64,
    },
    /// Convective (`*FILM`-style) boundary condition on the boundary faces
    /// whose nodes are all contained in `nodes`:
    ///
    /// ```text
    ///   q . n = h (T_sink - T)
    /// ```
    ///
    /// with `q.n` counted into the fluid.  Implemented as
    /// `K += h (N, N)` and `f += h T_sink (N, 1)` on the faces, which is
    /// the `heatfac - h (T - sinktemp)` contribution of `src/film.f`.
    Film {
        /// Node indices defining one or more boundary faces.
        nodes: Vec<usize>,
        /// Film coefficient `h`.
        coefficient: f64,
        /// Sink (ambient) temperature.
        sink_temperature: f64,
    },
}

/// A CFD degree of freedom addressed by a linear constraint.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CfdDof {
    /// Velocity component `component` (0 = x, 1 = y, 2 = z) at `node`.
    Velocity {
        /// Node index.
        node: usize,
        /// Velocity component.
        component: usize,
    },
    /// Static pressure at `node`.
    Pressure {
        /// Node index.
        node: usize,
    },
    /// Static temperature at `node`.
    Temperature {
        /// Node index.
        node: usize,
    },
    /// Turbulent kinetic energy `k` at `node`.
    ///
    /// In addition to explicit `k` constraints, `src/applybounfem.f` applies
    /// the cyclic fluid pressure MPCs to the turbulence variables, so
    /// [`CfdDof::Pressure`] constraints are reused for `k` (`TurbulenceField`)
    /// as well unless the same node has an explicit `k` constraint.
    TurbulentKineticEnergy {
        /// Node index.
        node: usize,
    },
    /// Specific dissipation rate `omega` at `node`.
    ///
    /// See [`CfdDof::TurbulentKineticEnergy`] for the reuse of the cyclic
    /// pressure MPCs.
    SpecificDissipation {
        /// Node index.
        node: usize,
    },
}

/// A linear multi-point constraint `dependent = offset + sum(c * master)`.
///
/// Constraints are applied to velocity, pressure and temperature degrees of
/// freedom.  The periodic relations of the CalculiX Couette decks
/// (`*EQUATION`, e.g. `-u(node 1, dof 1) + u(node 5, dof 1) = 0`) are the
/// homogeneous case:
///
/// ```
/// use ccx_cfd::{CfdConstraint, CfdDof};
///
/// let c = CfdConstraint {
///     dependent: CfdDof::Velocity { node: 0, component: 0 },
///     masters: vec![(CfdDof::Velocity { node: 4, component: 0 }, 1.0)],
///     offset: 0.0,
/// };
/// assert_eq!(c.offset, 0.0);
/// ```
///
/// A velocity constraint may mix components and nodes; a pressure or
/// temperature constraint may only reference dofs of the same field.
#[derive(Debug, Clone, PartialEq)]
pub struct CfdConstraint {
    /// The dependent degree of freedom.
    pub dependent: CfdDof,
    /// Master terms `(dof, coefficient)`.
    pub masters: Vec<(CfdDof, f64)>,
    /// Constant term.
    pub offset: f64,
}

/// Turbulence model selector.
///
/// CalculiX implements k-epsilon, k-omega, BSL and SST inline in
/// `src/e_c3d_v1rhs.f`; all four are available through this crate.  The
/// equations, constants and wall/freestream boundary conditions are the ones
/// of that routine (see [`crate::CfdTurbulence`] and the crate documentation).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum CfdTurbulenceModel {
    /// Laminar flow (default).
    #[default]
    None,
    /// Standard k-epsilon written in the k-omega variables (`iturbulent = 1`).
    KEpsilon,
    /// Wilcox k-omega (`iturbulent = 2`).
    KOmega,
    /// Menter BSL (`iturbulent = 3`).
    Bsl,
    /// Menter SST (`iturbulent = 4`).
    Sst,
}

impl CfdTurbulenceModel {
    /// Name used in error messages and in the CalculiX `*CFD` card.
    pub fn name(self) -> &'static str {
        match self {
            Self::None => "NONE",
            Self::KEpsilon => "K-EPSILON",
            Self::KOmega => "K-OMEGA",
            Self::Bsl => "BSL",
            Self::Sst => "SST",
        }
    }
}

/// Freestream and wall data of the turbulence models.
///
/// CalculiX reads the freestream velocity `U_inf` and the typical length `L`
/// of the computational domain from `*VALUES AT INFINITY` (`physcon(5)` and
/// `physcon(8)` of `src/valuesatinfinitys.f`).  The turbulence variables there
/// are (`src/initialcfdfem.f`)
///
/// ```text
///   omega_inf = 10 U_inf / L
///   k_inf     = 10^(-3.5) omega_inf
/// ```
///
/// `wall_nodes` is the `SOLIDSURFACE` set of the deck (k = 0 and the Menter
/// omega wall value) and `freestream_nodes` the `FREESTREAM SURFACE` set
/// (inlet/outlet, where `k_inf` and `omega_inf` are imposed).  Both sets are
/// optional: when they are empty the solver infers them from the velocity and
/// pressure boundary conditions (nodes with all three components fixed to zero
/// are walls; nodes with a non-zero prescribed speed or a prescribed pressure
/// are freestream).  Deck-driven runs should pass the actual sets.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CfdTurbulenceInput<'a> {
    /// Freestream velocity magnitude `U_inf` (`*VALUES AT INFINITY`, second
    /// entry).
    pub freestream_velocity: f64,
    /// Typical length of the computational domain `L` (`*VALUES AT INFINITY`,
    /// fifth entry).
    pub reference_length: f64,
    /// `SOLIDSURFACE` node set.
    pub wall_nodes: &'a [usize],
    /// `FREESTREAM SURFACE` node set.
    pub freestream_nodes: &'a [usize],
}

/// A local coordinate frame for vector boundary conditions and for rotating
/// degrees of freedom between local and global coordinates.
///
/// The conventions are those of `src/transformatrix.f` (`*TRANSFORM,TYPE=R`
/// and `TYPE=C`):
///
/// * the columns of the local-to-global matrix are the orthonormal axes
///   `e1`, `e2`, `e3`: `u_global = e1 u_1 + e2 u_2 + e3 u_3`;
/// * a rectangular frame is defined by its first two axes `e1`, `e2`
///   (Gram-Schmidt orthonormalised, `e3 = e1 x e2`);
/// * a cylindrical frame is defined by a point on its axis and the axis
///   direction; axis 1 is radial, axis 2 is tangential (`e3 x e1`) and
///   axis 3 is axial.
///
/// Pressure and temperature are scalars and do not depend on the frame.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum CfdLocalFrame {
    /// Cartesian frame defined by its first two axes.
    Rectangular {
        /// Local axis 1.
        e1: [f64; 3],
        /// Local axis 2 (orthogonalised against `e1`).
        e2: [f64; 3],
    },
    /// Cylindrical frame about the line through `origin` along `axis`.
    Cylindrical {
        /// A point on the rotation axis.
        origin: [f64; 3],
        /// Rotation axis direction (normalized internally).
        axis: [f64; 3],
    },
}

fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn norm3(a: [f64; 3]) -> f64 {
    dot3(a, a).sqrt()
}

fn finite3(a: [f64; 3]) -> bool {
    a.iter().all(|v| v.is_finite())
}

impl CfdLocalFrame {
    /// Orthonormal local axes `[e1, e2, e3]` (local-to-global matrix
    /// columns) at `point`.
    ///
    /// # Errors
    ///
    /// [`CfdError::InvalidLocalFrame`] if an axis is zero, non-finite or
    /// (for a rectangular frame) the two supplied axes are parallel.
    pub fn axes_at(&self, point: [f64; 3]) -> Result<[[f64; 3]; 3], CfdError> {
        if !finite3(point) {
            return Err(CfdError::InvalidLocalFrame {
                what: "non-finite evaluation point",
            });
        }
        match *self {
            Self::Rectangular { e1, e2 } => {
                if !finite3(e1) || !finite3(e2) {
                    return Err(CfdError::InvalidLocalFrame {
                        what: "non-finite rectangular axes",
                    });
                }
                let n1 = norm3(e1);
                if n1 <= 1e-30 {
                    return Err(CfdError::InvalidLocalFrame {
                        what: "zero first axis",
                    });
                }
                let e1n = [e1[0] / n1, e1[1] / n1, e1[2] / n1];
                let proj = dot3(e2, e1n);
                let mut e2p = [
                    e2[0] - proj * e1n[0],
                    e2[1] - proj * e1n[1],
                    e2[2] - proj * e1n[2],
                ];
                let n2 = norm3(e2p);
                if n2 <= 1e-30 {
                    return Err(CfdError::InvalidLocalFrame {
                        what: "second axis is parallel to the first",
                    });
                }
                e2p = [e2p[0] / n2, e2p[1] / n2, e2p[2] / n2];
                let e3 = cross3(e1n, e2p);
                Ok([e1n, e2p, e3])
            }
            Self::Cylindrical { origin, axis } => {
                if !finite3(origin) || !finite3(axis) {
                    return Err(CfdError::InvalidLocalFrame {
                        what: "non-finite cylindrical frame",
                    });
                }
                let n_axis = norm3(axis);
                if n_axis <= 1e-30 {
                    return Err(CfdError::InvalidLocalFrame {
                        what: "zero cylindrical axis",
                    });
                }
                let e3 = [axis[0] / n_axis, axis[1] / n_axis, axis[2] / n_axis];
                let r = [
                    point[0] - origin[0],
                    point[1] - origin[1],
                    point[2] - origin[2],
                ];
                let axial = dot3(r, e3);
                let radial = [
                    r[0] - axial * e3[0],
                    r[1] - axial * e3[1],
                    r[2] - axial * e3[2],
                ];
                let n_r = norm3(radial);
                let e1 = if n_r > 1e-10 {
                    [radial[0] / n_r, radial[1] / n_r, radial[2] / n_r]
                } else {
                    // A point on the axis has no preferred radial direction:
                    // use the same arbitrary perpendicular vector as
                    // `transformatrix.f`.
                    let mut guess = if e3[0].abs() > 1e-10 {
                        [-e3[1] / e3[0], 1.0, 0.0]
                    } else if e3[1].abs() > 1e-10 {
                        [0.0, -e3[2] / e3[1], 1.0]
                    } else {
                        [1.0, 0.0, -e3[0] / e3[2]]
                    };
                    let ng = norm3(guess);
                    guess = [guess[0] / ng, guess[1] / ng, guess[2] / ng];
                    guess
                };
                let e2 = cross3(e3, e1);
                Ok([e1, e2, e3])
            }
        }
    }

    /// Rotate a vector from local to global coordinates at `point`.
    ///
    /// # Errors
    ///
    /// The errors of [`CfdLocalFrame::axes_at`].
    pub fn to_global(&self, point: [f64; 3], local: [f64; 3]) -> Result<[f64; 3], CfdError> {
        let [e1, e2, e3] = self.axes_at(point)?;
        Ok([
            local[0] * e1[0] + local[1] * e2[0] + local[2] * e3[0],
            local[0] * e1[1] + local[1] * e2[1] + local[2] * e3[1],
            local[0] * e1[2] + local[1] * e2[2] + local[2] * e3[2],
        ])
    }

    /// Rotate a vector from global to local coordinates at `point`.
    ///
    /// # Errors
    ///
    /// The errors of [`CfdLocalFrame::axes_at`].
    pub fn to_local(&self, point: [f64; 3], global: [f64; 3]) -> Result<[f64; 3], CfdError> {
        let [e1, e2, e3] = self.axes_at(point)?;
        Ok([dot3(e1, global), dot3(e2, global), dot3(e3, global)])
    }
}

/// Volumetric body force of the incompressible flow.
///
/// The force density is the one of `src/e_c3d_v1rhs.f`:
///
/// ```text
///   bf = rho * acceleration
///      + rho * omega_squared * (q - (q . e3) e3)
///      + 2 * rho * sqrt(omega_squared) * (u x e3)
///   q  = x - axis_point,   e3 = axis_direction / |axis_direction|
/// ```
///
/// The second term is the centrifugal force and the third the Coriolis
/// acceleration in the rotating frame.  The sign of the rotation is carried
/// by `axis_direction`; a deck `*DLOAD,CENTRIF` with magnitude `omx`
/// maps to `omega_squared = omx` (`omx = |Omega|^2`), while
/// [`CfdBodyForce::rotation`] accepts the angular speed directly.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct CfdBodyForce {
    /// Constant body acceleration (e.g. gravity) in global coordinates
    /// (`bodyfx` of the source).
    pub acceleration: [f64; 3],
    /// A point on the rotation axis (`p1`).
    pub axis_point: [f64; 3],
    /// Rotation axis direction (`p2`, normalized internally).
    pub axis_direction: [f64; 3],
    /// Squared angular speed `|Omega|^2` (`omx` of the source).  Must be
    /// finite and `>= 0`; zero disables the rotation terms.
    pub omega_squared: f64,
}

impl CfdBodyForce {
    /// No body force.
    pub fn none() -> Self {
        Self::default()
    }

    /// Constant acceleration (gravity or any uniform body acceleration).
    pub fn gravity(acceleration: [f64; 3]) -> Self {
        Self {
            acceleration,
            ..Self::default()
        }
    }

    /// Rotation with angular speed `angular_velocity` (rad/s) about the axis
    /// through `axis_point` along `axis_direction`.
    ///
    /// A negative `angular_velocity` reverses `axis_direction` so that the
    /// rotation vector is always `|angular_velocity|` times the stored unit
    /// axis.
    pub fn rotation(axis_point: [f64; 3], axis_direction: [f64; 3], angular_velocity: f64) -> Self {
        let (axis_direction, omega_squared) = if angular_velocity < 0.0 {
            (
                [-axis_direction[0], -axis_direction[1], -axis_direction[2]],
                angular_velocity * angular_velocity,
            )
        } else {
            (axis_direction, angular_velocity * angular_velocity)
        };
        Self {
            acceleration: [0.0; 3],
            axis_point,
            axis_direction,
            omega_squared,
        }
    }

    /// `true` when neither acceleration nor rotation is active.
    pub fn is_zero(&self) -> bool {
        self.acceleration == [0.0; 3] && self.omega_squared == 0.0
    }
}

/// Additional problem data for the advanced CFD entry points.
///
/// The default is the historical isothermal, unconstrained problem, so
/// [`crate::solve_steady`] behaves exactly as before.
#[derive(Debug, Clone, Copy)]
pub struct CfdSetup<'a> {
    /// Linear constraints applied to velocity, pressure and temperature.
    pub constraints: &'a [CfdConstraint],
    /// Thermal data; enables the energy equation when `Some`.
    pub thermal: Option<CfdThermal>,
    /// Turbulence model.
    pub turbulence: CfdTurbulenceModel,
    /// Freestream/wall data of the turbulence model; when `None` the solver
    /// derives them from the boundary conditions and the mesh bounding box.
    pub turbulence_input: Option<CfdTurbulenceInput<'a>>,
}

impl Default for CfdSetup<'_> {
    fn default() -> Self {
        Self {
            constraints: &[],
            thermal: None,
            turbulence: CfdTurbulenceModel::None,
            turbulence_input: None,
        }
    }
}

/// Convective stabilisation of the momentum equation.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Stabilization {
    /// Plain Galerkin weighting (no characteristic/SUPG term).
    ///
    /// The pressure-projection step still keeps the pressure field free of
    /// checkerboarding, but convection-dominated flows can oscillate.
    None,
    /// Characteristic-based (CBS) / SUPG weighting of the momentum residual
    /// plus the PSPG-type pressure operator of the projection step.
    SupgPspg {
        /// Scale factor of the characteristic time.  The momentum weighting
        /// is `N_a + tau_scale * (dt/2) * (u . grad N_a)`, matching the
        /// `dtimef2 = dt/2` coefficient of `src/e_c3d_v1rhs.f` when
        /// `tau_scale = 1`.
        tau_scale: f64,
    },
}

/// Solver controls.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CfdOptions {
    /// If `true`, iterate the pseudo-transient scheme to steady state.
    pub steady: bool,
    /// Time step.  For `steady` a non-positive value selects the automatic
    /// step of `src/compdt.f`; for transient runs it must be positive.
    pub dt: f64,
    /// Number of time steps of a transient run (ignored when `steady`).
    pub steps: usize,
    /// Weight of the pressure correction in the theta-method
    /// (`1.0` = backward Euler, exactly mass conserving).
    pub theta: f64,
    /// Maximum number of pseudo-time steps of a steady run.
    pub max_iter: usize,
    /// Relative convergence tolerance of the steady iteration.
    pub tol: f64,
    /// Convective stabilisation.
    pub stabilization: Stabilization,
}

impl Default for CfdOptions {
    fn default() -> Self {
        Self {
            steady: true,
            dt: 0.0,
            steps: 1,
            theta: 1.0,
            max_iter: 2000,
            tol: 1e-8,
            stabilization: Stabilization::SupgPspg { tau_scale: 1.0 },
        }
    }
}

/// Turbulence fields needed by the `TURB3DF` output block.
///
/// The vectors are empty for a laminar run.  The layout matches
/// `src/frdfluidfem.f`: `k`, `omega`, `nut = k/omega` (as written there, not
/// the SST-limited viscosity used in the momentum equation), `y+`, `u+`.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct CfdTurbulence {
    /// Turbulent kinetic energy `k`.
    pub kinetic_energy: Vec<f64>,
    /// Specific dissipation rate `omega`.
    pub specific_dissipation: Vec<f64>,
    /// Kinematic eddy viscosity `nut = k/omega` (`NUT` of `TURB3DF`).
    pub eddy_viscosity: Vec<f64>,
    /// Dimensionless wall distance `y+`.
    pub y_plus: Vec<f64>,
    /// Dimensionless wall velocity `u+`.
    pub u_plus: Vec<f64>,
}

/// Viscous stress at one element integration point.
///
/// This is the data of the `SVF` (`VSTRES`) `.dat`/`.frd` output: CalculiX
/// writes one row per element and integration point
/// (`calstressheatfluxfem.f` -> `sti(6,mint3d,ne)` ->
/// `printoutintfluidfem.f`), not a nodal average.  The component order is the
/// one of that routine and of the `SVF` header:
///
/// ```text
///   [sxx, syy, szz, sxy, sxz, syz]
/// ```
///
/// Note that this differs from [`CfdResult::stress`], whose layout is
/// `[sxx, syy, szz, sxy, syz, szx]` (the `VSTRES` FRD convention).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CfdStressPoint {
    /// 0-based element index in [`CfdMesh::etypes`].
    pub element: usize,
    /// 0-based integration-point index in the element rule.
    pub point: usize,
    /// Stress components `[sxx, syy, szz, sxy, sxz, syz]`.
    pub stress: [f64; 6],
}

/// Converged (or last) state of a CFD calculation.
#[derive(Debug, Clone, PartialEq)]
pub struct CfdResult {
    /// Velocity at every mesh node.
    pub velocities: Vec<[f64; 3]>,
    /// Static pressure at every mesh node.
    pub pressures: Vec<f64>,
    /// Static temperature at every mesh node.
    ///
    /// Equal to the prescribed/initial values when no [`CfdThermal`] data is
    /// supplied; otherwise the solution of the energy equation.
    pub temperatures: Vec<f64>,
    /// Nodal viscous stress tensor `[sxx, syy, szz, sxy, syz, szx]`
    /// (extrapolated from the integration points), the data of the `VSTRES`
    /// and `SVF` blocks.
    pub stress: Vec<[f64; 6]>,
    /// Viscous stress at every element integration point (`SVF`/`VSTRES`,
    /// `printoutintfluidfem.f` layout `[sxx, syy, szz, sxy, sxz, syz]`).
    ///
    /// The entries are ordered by element and then by integration point.
    pub stress_points: Vec<CfdStressPoint>,
    /// Turbulence fields (`TURB3DF`); `None` for a laminar run.
    pub turbulence: Option<CfdTurbulence>,
    /// Number of pseudo-time (steady) or time (transient) steps performed.
    pub iterations: usize,
    /// Whether the steady iteration reached [`CfdOptions::tol`].
    ///
    /// Always `true` for the intermediate states of a transient run.
    pub converged: bool,
    /// Accumulated pseudo-time (steady) or physical time (transient).
    pub time: f64,
}
