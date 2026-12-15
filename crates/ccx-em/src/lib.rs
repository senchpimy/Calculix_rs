//! Electromagnetic formulations for the CalculiX Rust port.
//!
//! This crate ports the *magnetic induction* part of CalculiX
//! (`../src/electromagnetics.c`, `../src/e_c3d_em.f`,
//! `../src/mafillem.f`, `../src/mafillfreq_em.f`, `../src/resultsem.f`,
//! `../src/magneticenergy.f`, `../src/materialdata_em.f`) and Section
//! "Electromagnetism" of `../doc/CalculiX.tex`.
//!
//! # Degrees of freedom
//!
//! CalculiX uses five dofs per node for electromagnetic elements
//! (`e_c3d_em.f`): `A_x, A_y, A_z` (magnetic vector potential), `v` (the
//! electric scalar potential with `V = dv/dt`, `*BOUNDARY` dof 8) and `P`
//! (the magnetic scalar potential of the air domain). This crate implements
//! the *A* and *A-V* formulations:
//!
//! | domain (CalculiX) | equation | dofs per node here |
//! |---|---|---|
//! | 2: conducting body (A-V) | `curl(1/mu curl A) + sigma dA/dt + sigma grad V = 0`, `div[sigma(dA/dt+grad V)] = 0` | 4 (`A_x, A_y, A_z, v`) |
//! | 3: air that completes the body (A) | `curl(1/mu curl A) = 0` | 3 (`A_x, A_y, A_z`) |
//! | 1: remaining air (P) | `div[mu(T_0 - grad P)] = 0` | *not implemented* |
//!
//! The dof layout is therefore **node-major**: `potential[node * n + c]` with
//! `n = 3` when `EmProperties::conductivity == 0` and `n = 4` otherwise (see
//! [`EmProperties::dofs_per_node`] and [`em_dofs_per_node`]). Boundary
//! conditions passed to [`solve_em`] use the same global numbering,
//! `dof = node * n + component`.
//!
//! Domain 1 (and therefore the Biot-Savart source field `T_0` of
//! `../src/biosav.c` together with the interface MPCs of
//! `../src/generateeminterfaces.f` / `../src/createinterfacempcs.f`) is out of
//! scope: with a single material for the whole mesh there is no air/body
//! interface to tie. The same volume current is instead applied directly as an
//! impressed current density ([`EmCurrentSource`]), which drives the A
//! formulation exactly like the surface term `F_A` of `e_c3d_em.f` does.
//!
//! # Formulation
//!
//! With `B = curl A` and `E = -d(A + grad v)/dt` (Eqs. `defB`, `defE`, and the
//! substitution `V = dv/dt` that makes the matrices symmetric, all in
//! `doc/CalculiX.tex`), the weak form of the conducting domain is
//!
//! ```text
//! int 1/mu (curl dA . curl A) + 1/mu (div dA)(div A)
//!     + dA . sigma (dA/dt + grad dv/dt)  =  int dA . J
//! int grad dv . sigma (dA/dt + grad dv/dt) = 0
//! ```
//!
//! with the Coulomb gauge enforced by the `-grad(1/mu div A)` regularisation of
//! Eq. `meq4` (the `K_AA` matrix of `e_c3d_em.f` is thus the vector
//! Laplacian, not the bare curl-curl operator). The element matrices are
//! documented on [`assembly`].
//!
//! Time integration: harmonic (`(K + i omega M) U = F`, `mafillfreq_em.f`) and
//! implicit Euler (`(K + M/dt) U_n = F + M U_{n-1}/dt`,
//! `electromagnetics.c`). The fields are reported as `B = curl A` and
//! `E = -d(A + grad v)/dt` (`resultsem.f`), and the Joule heating density as
//! `sigma |E|^2`.
//!
//! # Boundary conditions, gauge and well-posedness
//!
//! Boundary conditions are Dirichlet conditions on the global dofs
//! (`dof = node * dofs_per_node + component`, see [`em_dofs_per_node`]); there
//! is no MPC support. A few consequences of the formulation have to be
//! respected, otherwise the system is singular ([`EmError::SingularSystem`]):
//!
//! * The vector-Laplacian operator of the A formulation has the kernel
//!   `curl A = 0, div A = 0`. Every globally *affine* field with those
//!   properties is therefore a zero-energy mode (three translations plus five
//!   traceless symmetric stretches) - the gauge freedom of the Coulomb gauge.
//!   A magnetostatic model without any boundary condition on `A` is singular;
//!   fixing `A = 0` (equivalently `B . n = 0`) on the outer boundary, or
//!   `A . n = 0` plus one anchor, removes it. In harmonic and transient
//!   analyses the mass matrix removes the gauge freedom, but the model still
//!   needs a boundary at which the field is prescribed.
//! * The electric scalar potential `v` of the A-V formulation has to be fixed
//!   in at least one node for harmonic and transient analyses
//!   ([`EmError::UndeterminedScalarPotential`]; "the electric potential has to
//!   be fixed in one node", `doc/CalculiX.tex`, `*BOUNDARY` dof 8 in
//!   CalculiX). Magnetostatic analyses ignore `v`; this crate holds all `v`
//!   dofs at zero for them.
//! * The natural (Neumann) boundary condition of the A-V formulation is
//!   `sigma (dA/dt + grad dv/dt) . n = 0`. If a model truncates an *invariant*
//!   direction (say a long bar modelled with a single element through the
//!   thickness), that condition is violated on the truncation faces; fix `v`
//!   there (the exact one-dimensional solutions have `v = 0`), or model the
//!   full three-dimensional field.
//! * Only 3D continuum elements are supported, exactly like
//!   `../src/e_c3d_em.f`: the vector potential has three components and
//!   CalculiX has no 2D electromagnetic element either. Plane, axisymmetric,
//!   beam and shell elements return [`EmError::UnsupportedElement`].
//! * The magnetic scalar potential domain of CalculiX (domain 1) and the
//!   interface MPCs between the domains are not implemented, so the air next
//!   to a body is either part of the A domain (same mesh, `A` unknown) or not
//!   modelled at all.
//!
//! # Deviations from CalculiX
//!
//! * The coil current is not computed with the heat-transfer analogy of
//!   `../src/electromagnetics.c` and there are no shell coils; the driving
//!   term is the impressed current density [`EmCurrentSource`]
//!   (`f_A(iK) = int phi_i J_K dV`), which is the volume counterpart of
//!   CalculiX's Biot-Savart surface term.
//! * `EmProperties` is a single linear, isotropic material for the whole mesh
//!   (the contract has no material index), so there is no air/body interface
//!   and no temperature dependence of `mu`/`sigma`.
//! * The permittivity is accepted but unused, as in CalculiX ("for the present
//!   applications epsilon and D are not needed", `doc/CalculiX.tex`).
//! * The linear solver is a sparse skyline `L D L^T` (complex symmetric,
//!   reverse Cuthill-McKee ordering, no pivoting) instead of SPOOLES/PARDISO.
//!   It is adequate for the model sizes of this port and reports a singular
//!   system with the offending equation.
//! * `doc/CalculiX.tex` prints `E = -i omega [A - grad v]` while
//!   `../src/resultsem.f` uses `E = -[A + grad v]`; this crate follows the
//!   *code* (and Eq. `defE`, `E = -dA/dt - grad V`).
//!
//! # Example
//!
//! ```
//! use ccx_em::{EmMesh, EmProperties, EmOptions, solve_em};
//! use ccx_model::ElementType;
//!
//! // Unit cube, one C3D8 element, magnetostatic, A_z prescribed on z = 1.
//! let mesh = EmMesh {
//!     etypes: vec![ElementType::C3D8],
//!     connectivity: vec![vec![0, 1, 2, 3, 4, 5, 6, 7]],
//!     coords: vec![
//!         [0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0],
//!         [0.0, 0.0, 1.0], [1.0, 0.0, 1.0], [1.0, 1.0, 1.0], [0.0, 1.0, 1.0],
//!     ],
//! };
//! let props = EmProperties { conductivity: 0.0, permeability: 1.256_637_062e-6, permittivity: 0.0 };
//! let mut bcs = Vec::new();
//! for n in 0..8 {
//!     bcs.push((3 * n, 0.0));
//!     bcs.push((3 * n + 1, 0.0));
//! }
//! // Pin the single A_z mode that the boundary does not fix.
//! bcs.push((3 * 7 + 2, 0.0));
//! let result = solve_em(&mesh, &props, &bcs, &EmOptions::default()).unwrap();
//! assert_eq!(result[0].flux_density.len(), 8);
//! ```

#![forbid(unsafe_code)]

pub mod assembly;
mod complex;
mod error;
mod linalg;
pub mod mesh;
mod solve;

pub use assembly::{EmCurrentSource, EmSystem};
pub use complex::Complex;
pub use error::EmError;
pub use mesh::EmMesh;
pub use solve::{
    EmElementField, EmHarmonic, EmOptions, EmResult, assemble_em, assemble_system,
    assemble_with_sources, element_fields, element_fields_increment, magnetic_energy, solve_em,
    solve_em_with_sources, solve_harmonic, solve_transient,
};

use crate::mesh::dofs_per_node;

/// Electromagnetic material properties (linear, isotropic).
///
/// Reference: `../src/materialdata_em.f`, where `elcon(1)` is the magnetic
/// permeability and `alpha(1)` (from `*ELECTRICAL CONDUCTIVITY`, i.e. `alcon`)
/// the electrical conductivity. The permittivity is accepted for API
/// completeness but is **not** used: `doc/CalculiX.tex` discards `epsilon` and
/// `D` for the magnetic induction analyses ("For the present applications
/// `epsilon` and `D` are not needed and Equation (maxwell1) can be
/// discarded"), so displacement currents are not part of the formulation.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EmProperties {
    /// Electrical conductivity `sigma` in S/m (`*ELECTRICAL CONDUCTIVITY`).
    /// `0` selects the non-conducting A domain.
    pub conductivity: f64,
    /// Magnetic permeability `mu` in H/m (`*MAGNETIC PERMEABILITY`).
    pub permeability: f64,
    /// Electric permittivity (unused, stored for the contract).
    pub permittivity: f64,
}

impl Default for EmProperties {
    fn default() -> Self {
        Self {
            conductivity: 0.0,
            permeability: 4.0e-7 * std::f64::consts::PI,
            permittivity: 8.854_187_817e-12,
        }
    }
}

impl EmProperties {
    /// Number of unknowns per node: 3 (`A`) for a non-conducting material,
    /// 4 (`A` plus the electric scalar potential `v`) otherwise.
    pub fn dofs_per_node(&self) -> usize {
        dofs_per_node(self)
    }

    /// Validates the material data.
    ///
    /// # Errors
    /// [`EmError::InvalidProperty`] for a non-finite or non-positive
    /// permeability, a negative or non-finite conductivity, or a negative
    /// permittivity.
    pub fn validate(&self) -> Result<(), EmError> {
        if !self.permeability.is_finite() || self.permeability <= 0.0 {
            return Err(EmError::InvalidProperty {
                name: "permeability",
                value: self.permeability,
            });
        }
        if !self.conductivity.is_finite() || self.conductivity < 0.0 {
            return Err(EmError::InvalidProperty {
                name: "conductivity",
                value: self.conductivity,
            });
        }
        if !self.permittivity.is_finite() || self.permittivity < 0.0 {
            return Err(EmError::InvalidProperty {
                name: "permittivity",
                value: self.permittivity,
            });
        }
        Ok(())
    }
}

/// Number of unknowns per node of an electromagnetic discretisation.
///
/// 3 for the magnetic vector potential alone (`conductivity == 0`), 4 when the
/// electric scalar potential `v` is carried as well. See the crate docs for
/// the layout.
pub fn em_dofs_per_node(properties: &EmProperties) -> usize {
    dofs_per_node(properties)
}

/// Vacuum permeability `mu_0` in H/m.
pub const MU0: f64 = 1.256_637_061_435_917_3e-6;
