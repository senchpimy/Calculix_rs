//! Solution drivers and post-processing of the electromagnetic problem.

use std::f64::consts::PI;

use ccx_fem::shape::ShapeKind;
use ccx_model::ElementType;

use crate::assembly::{DofLayout, EmCurrentSource, EmSystem, assemble_raw};
use crate::complex::Complex;
use crate::error::EmError;
use crate::linalg::Skyline;
use crate::mesh::{EmMesh, centroid_point, shape_at, solid_shape};
use crate::{EmProperties, dofs_per_node};

/// Solver options of an electromagnetic analysis.
///
/// The three analyses of `../src/electromagnetics.c` are selected like this:
///
/// * `frequency == Some(f)`, `f > 0`: steady-state harmonic (AC) analysis at
///   `omega = 2 pi f` (`nmethod == 10`, `*ELECTROMAGNETICS, FREQUENCY`), i.e.
///   the complex system `(K + i omega M) U = F` of
///   `../src/mafillfreq_em.f`;
/// * `frequency == Some(0.0)` or (`frequency == None` and `steady`):
///   magnetostatic analysis (`nmethod == 8`, `*ELECTROMAGNETICS,
///   MAGNETOSTATICS`): `K U = F`;
/// * otherwise: implicit transient analysis (`nmethod == 9`) with `steps`
///   equal implicit-Euler increments of size `dt`:
///   `(K + M/dt) U_n = F + M U_{n-1}/dt`, exactly the `ad = adb/dtime + ad`
///   of `../src/electromagnetics.c`.
///
/// `tol` is the maximum accepted relative residual of the linear solve
/// (`|A u - b| / |b|`); values below `1e-12` are clamped to `1e-12`.
#[derive(Debug, Clone, PartialEq)]
pub struct EmOptions {
    /// Excitation frequency in 1/s (`None` for static/transient).
    pub frequency: Option<f64>,
    /// Request a magnetostatic (steady) analysis when no frequency is given.
    pub steady: bool,
    /// Time increment of the implicit transient analysis.
    pub dt: f64,
    /// Number of time increments of the transient analysis.
    pub steps: usize,
    /// Relative residual tolerance of the linear solve.
    pub tol: f64,
}

impl Default for EmOptions {
    fn default() -> Self {
        Self {
            frequency: None,
            steady: true,
            dt: 0.0,
            steps: 0,
            tol: 1e-10,
        }
    }
}

/// The analysis selected by [`EmOptions`].
#[derive(Debug, Clone, Copy, PartialEq)]
enum Mode {
    Magnetostatic,
    Harmonic(f64),
    Transient,
}

impl EmOptions {
    fn mode(&self) -> Result<Mode, EmError> {
        match self.frequency {
            Some(f) if !f.is_finite() || f < 0.0 => Err(EmError::BadOptions(
                "frequency must be finite and non-negative",
            )),
            Some(f) if f > 0.0 => Ok(Mode::Harmonic(2.0 * PI * f)),
            Some(_) => Ok(Mode::Magnetostatic),
            None if self.steady => Ok(Mode::Magnetostatic),
            None => {
                if !self.dt.is_finite() || self.dt <= 0.0 {
                    return Err(EmError::BadOptions("dt must be positive"));
                }
                if self.steps == 0 {
                    return Err(EmError::BadOptions("steps must be at least one"));
                }
                Ok(Mode::Transient)
            }
        }
    }
}

/// Result of one electromagnetic solution (one time instant, or one part of a
/// harmonic phasor).
///
/// * `potential` holds the nodal unknowns in the natural dof ordering: three
///   components of the magnetic vector potential `A` per node and, when the
///   material conducts (`conductivity > 0`), the electric scalar potential
///   `v` as a fourth value. `potential[node * dofs_per_node + component]`.
/// * `flux_density` is `B = curl A` and `electric_field` is
///   `E = -d(A + grad v)/dt` (see [`crate::em_dofs_per_node`]), both averaged
///   from the element centroids onto the nodes (equal weights per adjacent
///   element, the same simple extrapolation the other crate drivers use).
///
/// For a harmonic analysis [`crate::solve_em`] returns two results: the real
/// and the imaginary part of the phasor, i.e. `u(t) = Re(U e^{i omega t})`
/// with `U = potential[0] + i potential[1]`.
#[derive(Debug, Clone, PartialEq)]
pub struct EmResult {
    /// Nodal unknowns (`3` or `4` values per node, node-major).
    pub potential: Vec<f64>,
    /// Nodal magnetic flux density `B`.
    pub flux_density: Vec<[f64; 3]>,
    /// Nodal electric field `E`.
    pub electric_field: Vec<[f64; 3]>,
    /// Time of the solution (0 for static and harmonic analyses).
    pub time: f64,
}

/// Complex solution of a steady-state harmonic analysis.
#[derive(Debug, Clone, PartialEq)]
pub struct EmHarmonic {
    /// Complex nodal unknowns (`3` or `4` values per node, node-major).
    pub potential: Vec<Complex>,
    /// Complex nodal magnetic flux density.
    pub flux_density: Vec<[Complex; 3]>,
    /// Complex nodal electric field.
    pub electric_field: Vec<[Complex; 3]>,
    /// Complex nodal induced current density `J = sigma E`.
    pub current_density: Vec<[Complex; 3]>,
    /// Angular frequency `omega = 2 pi f`.
    pub omega: f64,
}

/// Fields at the centroid data of one element.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EmElementField {
    /// Zero-based element index.
    pub element: usize,
    /// Element centroid.
    pub centroid: [f64; 3],
    /// `B = curl A` at the centroid.
    pub flux_density: [f64; 3],
    /// Electric field at the centroid.
    pub electric_field: [f64; 3],
    /// Induced current density `sigma E` at the centroid.
    pub current_density: [f64; 3],
    /// `|B|^2 / (2 mu)`.
    pub magnetic_energy_density: f64,
    /// Joule heating density `sigma |E|^2`.
    pub joule_heating: f64,
}

// ---------------------------------------------------------------------------
// Problem set-up
// ---------------------------------------------------------------------------

/// Pre-assembled problem (matrices independent of the time integration).
struct Problem {
    layout: DofLayout,
    k: Skyline,
    m: Skyline,
    f: Vec<Complex>,
    per_node: usize,
}

impl Problem {
    fn new(
        mesh: &EmMesh,
        properties: &EmProperties,
        sources: &[EmCurrentSource],
    ) -> Result<Self, EmError> {
        properties.validate()?;
        mesh.validate()?;
        let per_node = dofs_per_node(properties);
        let layout = DofLayout::new(mesh, per_node);
        let (k, m, f) = assemble_raw(mesh, properties, sources, &layout)?;
        Ok(Self {
            layout,
            k,
            m,
            f,
            per_node,
        })
    }

    /// `K + i omega M`, `K + M/dt` or `K`, depending on the two parameters.
    fn operator(&self, omega: f64, dt: f64) -> Skyline {
        let mut a = self.k.clone();
        let n = a.n();
        let factor = if dt > 0.0 {
            Complex::from_real(1.0 / dt)
        } else {
            Complex::new(0.0, omega)
        };
        for i in 0..n {
            let lo = self.layout.lo[i];
            for j in lo..=i {
                let mv = self.m.get(i, j);
                if mv != Complex::ZERO {
                    a.add(i, j, mv * factor);
                }
            }
        }
        a
    }

    fn solve(
        &self,
        a: &Skyline,
        b: &[Complex],
        bcs: &[(usize, f64)],
        tol: f64,
    ) -> Result<Vec<Complex>, EmError> {
        let n = self.layout.n();
        let mut values: Vec<Option<f64>> = vec![None; n];
        let mut constrained = vec![false; n];
        for &(dof, value) in bcs {
            if dof >= n {
                return Err(EmError::BadBoundaryCondition { dof, n_dofs: n });
            }
            if !value.is_finite() {
                return Err(EmError::BadBoundaryValue { dof, value });
            }
            let g = self.layout.rank[dof];
            values[g] = Some(value);
            constrained[g] = true;
        }

        // Right-hand side, with the contribution of the prescribed values
        // moved to the left (the matrix is symmetric, so only the column
        // entries are needed).
        let mut rhs = b.to_vec();
        for (g, &value) in values.iter().enumerate() {
            let Some(value) = value else { continue };
            let vc = Complex::from_real(value);
            for i in 0..n {
                if constrained[i] {
                    continue;
                }
                let aig = a.get(i, g);
                if aig != Complex::ZERO {
                    rhs[i] -= aig * vc;
                }
            }
        }
        let mut a_mod = a.clone();
        for (g, &value) in values.iter().enumerate() {
            let Some(value) = value else { continue };
            let lo_g = self.layout.lo[g];
            for k in lo_g..g {
                a_mod.set_zero(g, k);
            }
            for (i, _) in self.layout.lo.iter().enumerate().take(n).skip(g + 1) {
                if self.layout.lo[i] <= g {
                    a_mod.set_zero(i, g);
                }
            }
            a_mod.set_diagonal(g, Complex::ONE);
            rhs[g] = Complex::from_real(value);
        }

        let mut factor = a_mod.clone();
        let d = factor.factor().map_err(|equation| {
            let dof = self.layout.perm[equation];
            let undetermined_v = self.per_node == 4
                && dof % self.per_node == 3
                && !bcs.iter().any(|&(d, _)| d < n && d % self.per_node == 3);
            if undetermined_v {
                EmError::UndeterminedScalarPotential
            } else {
                EmError::SingularSystem { equation }
            }
        })?;
        let x = factor.solve_factored(&d, &rhs);

        // Residual gate.
        let residual = a_mod.mul_vec(&x);
        let mut rnorm = 0.0f64;
        let mut bnorm = 0.0f64;
        for i in 0..n {
            rnorm += (residual[i] - rhs[i]).norm_sqr();
            bnorm += rhs[i].norm_sqr();
        }
        let rel = rnorm.sqrt() / bnorm.sqrt().max(1e-300);
        if !rel.is_finite() || rel > tol.max(1e-12) {
            return Err(EmError::NotConverged {
                residual: rel,
                tol: tol.max(1e-12),
            });
        }
        Ok(x)
    }

    /// Permuted solution -> natural (node-major) ordering.
    fn natural(&self, u: &[Complex]) -> Vec<Complex> {
        let mut out = vec![Complex::ZERO; u.len()];
        for (eq, &dof) in self.layout.perm.iter().enumerate() {
            out[dof] = u[eq];
        }
        out
    }
}

// ---------------------------------------------------------------------------
// Public drivers
// ---------------------------------------------------------------------------

/// Assembles the electromagnetic system without boundary conditions.
///
/// For `omega > 0` the returned matrix is the complex harmonic operator
/// `K + i omega M` of `../src/mafillfreq_em.f`; for `omega == 0` it is the
/// magnetostatic `K`. The right-hand side is zero because no current source is
/// given (use [`assemble_with_sources`] or [`solve_em_with_sources`] to drive
/// the problem). Equation numbering follows
/// [`EmSystem::permutation`]; `EmSystem::get` is in that numbering, while
/// boundary conditions passed to the solve functions use the natural
/// `node * dofs_per_node + component` numbering.
///
/// # Errors
/// Any mesh or property error of [`EmMesh::validate`] and
/// [`EmProperties::validate`].
pub fn assemble_system(
    mesh: &EmMesh,
    properties: &EmProperties,
    omega: f64,
) -> Result<EmSystem, EmError> {
    assemble_with_sources(mesh, properties, &[], omega)
}

/// Like [`assemble_system`], with impressed current sources in the right-hand
/// side.
///
/// # Errors
/// Any mesh, property or source error.
pub fn assemble_with_sources(
    mesh: &EmMesh,
    properties: &EmProperties,
    sources: &[EmCurrentSource],
    omega: f64,
) -> Result<EmSystem, EmError> {
    if !omega.is_finite() || omega < 0.0 {
        return Err(EmError::BadOptions("omega must be finite and non-negative"));
    }
    let problem = Problem::new(mesh, properties, sources)?;
    let matrix = problem.operator(omega, 0.0);
    Ok(EmSystem {
        layout: problem.layout,
        matrix,
        rhs: problem.f,
    })
}

/// Assembles the harmonic/magnetostatic system and returns a compact
/// descriptor.
///
/// This is the function of the wave-6 contract. Its signature
/// `([f64; 3], Vec<f64>)` is interpreted as
///
/// * `.0 = [n_dofs, dofs_per_node, nnz]` — the size of the assembled system,
///   the number of unknowns per node (3 for the A formulation, 4 for A-V) and
///   the number of stored complex entries;
/// * `.1` — the complex right-hand side `F` stored interleaved as
///   `[Re F_0, Im F_0, Re F_1, Im F_1, ...]` in equation numbering.
///
/// The operator itself is returned by [`assemble_system`]; this entry point
/// exists for callers that only need to size the system (and for the contract
/// signature). There is no source argument, so `.1` is identically zero.
///
/// # Errors
/// Any mesh or property error.
pub fn assemble_em(
    mesh: &EmMesh,
    properties: &EmProperties,
    omega: f64,
) -> Result<([f64; 3], Vec<f64>), EmError> {
    let system = assemble_system(mesh, properties, omega)?;
    let stats = [
        system.n_dofs() as f64,
        system.dofs_per_node() as f64,
        system.nnz() as f64,
    ];
    let mut rhs = Vec::with_capacity(2 * system.n_dofs());
    for c in system.rhs() {
        rhs.push(c.re);
        rhs.push(c.im);
    }
    Ok((stats, rhs))
}

/// Solves the electromagnetic problem for the given boundary conditions.
///
/// `bcs` are `(dof, value)` pairs with the global dof
/// `dof = node * dofs_per_node + component` (see [`crate::em_dofs_per_node`]).
/// Every entry prescribes `u[dof] = value` (a Dirichlet condition, the
/// `*BOUNDARY` of CalculiX). For a conducting mesh (`conductivity > 0`) at
/// least one `v` dof (component 3) has to be prescribed, otherwise the
/// electric scalar potential is undefined and
/// [`EmError::UndeterminedScalarPotential`] is returned. There is no source
/// term in this entry point; use [`solve_em_with_sources`] to drive a coil.
///
/// # Errors
/// Mesh/property errors, bad boundary conditions, a singular system or a
/// failed residual check.
pub fn solve_em(
    mesh: &EmMesh,
    properties: &EmProperties,
    bcs: &[(usize, f64)],
    opts: &EmOptions,
) -> Result<Vec<EmResult>, EmError> {
    solve_em_with_sources(mesh, properties, bcs, &[], opts)
}

/// Same as [`solve_em`] but with impressed current densities (`J`).
///
/// The returned vector has one entry per solution:
///
/// * magnetostatic: one entry, `time = 0`;
/// * harmonic: two entries, the real and the imaginary part of the phasor
///   (both with `time = 0`);
/// * transient: `opts.steps` entries with `time = k * dt`.
///
/// # Errors
/// Mesh/property/source errors, bad boundary conditions, a singular system or
/// a failed residual check.
pub fn solve_em_with_sources(
    mesh: &EmMesh,
    properties: &EmProperties,
    bcs: &[(usize, f64)],
    sources: &[EmCurrentSource],
    opts: &EmOptions,
) -> Result<Vec<EmResult>, EmError> {
    match opts.mode()? {
        Mode::Magnetostatic => {
            let problem = Problem::new(mesh, properties, sources)?;
            let a = problem.operator(0.0, 0.0);
            // In a magnetostatic analysis the electric scalar potential does
            // not enter (`../src/electromagnetics.c`, nmethod == 8: the A-V
            // domain degenerates to the A formulation). The v unknowns are
            // therefore held at zero, which also makes the v block of the
            // otherwise empty operator regular.
            let mut bc_list = bcs.to_vec();
            if problem.per_node == 4 {
                for node in 0..mesh.n_nodes() {
                    bc_list.push((4 * node + 3, 0.0));
                }
            }
            let u = problem.solve(&a, &problem.f, &bc_list, opts.tol)?;
            let natural = problem.natural(&u);
            let fields = nodal_fields(mesh, properties, &natural, &[], 0.0, 0.0)?;
            Ok(vec![EmResult {
                potential: natural.iter().map(|c| c.re).collect(),
                flux_density: real3(&fields.b),
                electric_field: real3(&fields.e),
                time: 0.0,
            }])
        }
        Mode::Harmonic(omega) => {
            let result = harmonic(mesh, properties, bcs, sources, omega, opts.tol)?;
            Ok(vec![
                EmResult {
                    potential: result.potential.iter().map(|c| c.re).collect(),
                    flux_density: real3(&result.flux_density),
                    electric_field: real3(&result.electric_field),
                    time: 0.0,
                },
                EmResult {
                    potential: result.potential.iter().map(|c| c.im).collect(),
                    flux_density: imag3(&result.flux_density),
                    electric_field: imag3(&result.electric_field),
                    time: 0.0,
                },
            ])
        }
        Mode::Transient => solve_transient(mesh, properties, bcs, sources, opts, &[]),
    }
}

/// Steady-state harmonic solution at `omega` (complex phasors).
///
/// Returns the complex unknowns and fields of `(K + i omega M) U = F`
/// (`../src/mafillfreq_em.f`). The physical field is
/// `u(t) = Re(U e^{i omega t})`.
///
/// # Errors
/// See [`solve_em_with_sources`].
pub fn solve_harmonic(
    mesh: &EmMesh,
    properties: &EmProperties,
    bcs: &[(usize, f64)],
    sources: &[EmCurrentSource],
    omega: f64,
) -> Result<EmHarmonic, EmError> {
    harmonic(mesh, properties, bcs, sources, omega, 1e-10)
}

fn harmonic(
    mesh: &EmMesh,
    properties: &EmProperties,
    bcs: &[(usize, f64)],
    sources: &[EmCurrentSource],
    omega: f64,
    tol: f64,
) -> Result<EmHarmonic, EmError> {
    if !omega.is_finite() || omega <= 0.0 {
        return Err(EmError::BadOptions("omega must be finite and positive"));
    }
    let problem = Problem::new(mesh, properties, sources)?;
    let a = problem.operator(omega, 0.0);
    let u = problem.solve(&a, &problem.f, bcs, tol)?;
    let natural = problem.natural(&u);
    let fields = nodal_fields(mesh, properties, &natural, &[], 0.0, omega)?;
    Ok(EmHarmonic {
        potential: natural,
        flux_density: fields.b,
        electric_field: fields.e,
        current_density: fields.j,
        omega,
    })
}

/// Implicit transient solution starting from `initial` (natural ordering).
///
/// Each increment solves `(K + M/dt) u_n = f + M u_{n-1}/dt`, the implicit
/// Euler scheme of `../src/electromagnetics.c`; the electric field of an
/// increment is `E = -[(A_n - A_{n-1}) + (grad v_n - grad v_{n-1})]/dt`
/// (`../src/resultsem.f`).
///
/// # Errors
/// See [`solve_em_with_sources`].
pub fn solve_transient(
    mesh: &EmMesh,
    properties: &EmProperties,
    bcs: &[(usize, f64)],
    sources: &[EmCurrentSource],
    opts: &EmOptions,
    initial: &[f64],
) -> Result<Vec<EmResult>, EmError> {
    if opts.steady {
        return Err(EmError::BadOptions(
            "a transient analysis needs steady = false",
        ));
    }
    if !opts.dt.is_finite() || opts.dt <= 0.0 {
        return Err(EmError::BadOptions("dt must be positive"));
    }
    if opts.steps == 0 {
        return Err(EmError::BadOptions("steps must be at least one"));
    }
    let problem = Problem::new(mesh, properties, sources)?;
    let n = problem.layout.n();
    if !initial.is_empty() && initial.len() != n {
        return Err(EmError::BadOptions(
            "initial state has the wrong length (expected n_dofs)",
        ));
    }
    let mut previous = vec![Complex::ZERO; n];
    if !initial.is_empty() {
        for (eq, &dof) in problem.layout.perm.iter().enumerate() {
            previous[eq] = Complex::from_real(initial[dof]);
        }
    }
    let matrix = problem.operator(0.0, opts.dt);
    let mut results = Vec::with_capacity(opts.steps);
    for step in 1..=opts.steps {
        let mut rhs = problem.f.clone();
        let increment = problem.m.mul_vec(&previous);
        let factor = 1.0 / opts.dt;
        for (r, i) in rhs.iter_mut().zip(increment.iter()) {
            *r += *i * factor;
        }
        let u = problem.solve(&matrix, &rhs, bcs, opts.tol)?;
        let natural = problem.natural(&u);
        let prev_natural = problem.natural(&previous);
        let fields = nodal_fields(mesh, properties, &natural, &prev_natural, opts.dt, 0.0)?;
        results.push(EmResult {
            potential: natural.iter().map(|c| c.re).collect(),
            flux_density: real3(&fields.b),
            electric_field: real3(&fields.e),
            time: step as f64 * opts.dt,
        });
        previous = u;
    }
    Ok(results)
}

// ---------------------------------------------------------------------------
// Post-processing
// ---------------------------------------------------------------------------

struct NodalFields {
    b: Vec<[Complex; 3]>,
    e: Vec<[Complex; 3]>,
    j: Vec<[Complex; 3]>,
}

fn real3(v: &[[Complex; 3]]) -> Vec<[f64; 3]> {
    v.iter().map(|c| [c[0].re, c[1].re, c[2].re]).collect()
}

fn imag3(v: &[[Complex; 3]]) -> Vec<[f64; 3]> {
    v.iter().map(|c| [c[0].im, c[1].im, c[2].im]).collect()
}

/// Local nodal values of one element in natural dof ordering.
fn element_values(
    mesh: &EmMesh,
    element: usize,
    u: &[Complex],
    per_node: usize,
) -> Vec<[Complex; 4]> {
    mesh.connectivity[element]
        .iter()
        .map(|&n| {
            let base = n * per_node;
            [
                u[base],
                u[base + 1],
                u[base + 2],
                if per_node == 4 {
                    u[base + 3]
                } else {
                    Complex::ZERO
                },
            ]
        })
        .collect()
}

/// Shape data of one element at its centroid: shape family, Cartesian shape
/// gradients, shape values, centroid coordinates and Jacobian determinant.
type CentroidShapes = (ShapeKind, Vec<[f64; 3]>, Vec<f64>, [f64; 3], f64);

/// Centroid shape gradients and scalar shape values of one element.
fn centroid_shapes(mesh: &EmMesh, element: usize) -> Result<CentroidShapes, EmError> {
    let etype: &ElementType = &mesh.etypes[element];
    let kind = solid_shape(etype).ok_or_else(|| EmError::UnsupportedElement {
        element,
        etype: etype.clone(),
    })?;
    let coords: Vec<[f64; 3]> = mesh.connectivity[element]
        .iter()
        .map(|&n| mesh.coords[n])
        .collect();
    let point = centroid_point(kind);
    let (sv, dndx, det) = shape_at(element, kind, &coords, point)?;
    let mut centroid = [0.0f64; 3];
    for (a, &n) in sv.n.iter().enumerate() {
        for i in 0..3 {
            centroid[i] += n * coords[a][i];
        }
    }
    Ok((kind, dndx, sv.n, centroid, det))
}

/// `(B, E, centroid)` of one element at its centroid.
type CentroidFields = ([Complex; 3], [Complex; 3], [f64; 3]);

/// Fields of one element at its centroid.
fn centroid_fields(
    mesh: &EmMesh,
    element: usize,
    u: &[Complex],
    u_prev: &[Complex],
    dt: f64,
    omega: f64,
    per_node: usize,
) -> Result<CentroidFields, EmError> {
    let (_kind, dndx, shape, centroid, _det) = centroid_shapes(mesh, element)?;
    let values = element_values(mesh, element, u, per_node);
    // grad[k][i] = d A_i / d x_k
    let mut grad = [[Complex::ZERO; 3]; 3];
    for (a, g) in dndx.iter().enumerate() {
        for k in 0..3 {
            for i in 0..3 {
                grad[k][i] += values[a][i] * g[k];
            }
        }
    }
    let b = [
        grad[1][2] - grad[2][1],
        grad[2][0] - grad[0][2],
        grad[0][1] - grad[1][0],
    ];
    // Interpolated A and grad(v) at the centroid, used by the electric field.
    let mut e = [Complex::ZERO; 3];
    if per_node == 4 {
        let mut grad_v = [Complex::ZERO; 3];
        for (a, g) in dndx.iter().enumerate() {
            for k in 0..3 {
                grad_v[k] += values[a][3] * g[k];
            }
        }
        if omega > 0.0 {
            // E = -i omega (A + grad v)   (harmonic)
            let iw = Complex::new(0.0, omega);
            for k in 0..3 {
                let a = interpolate(&shape, &values, k);
                e[k] = -(iw * (a + grad_v[k]));
            }
        } else if dt > 0.0 {
            // E = -[(A - A_old) + (grad v - grad v_old)] / dt
            let prev = element_values(mesh, element, u_prev, per_node);
            let mut grad_v_old = [Complex::ZERO; 3];
            for (a, g) in dndx.iter().enumerate() {
                for k in 0..3 {
                    grad_v_old[k] += prev[a][3] * g[k];
                }
            }
            for k in 0..3 {
                let a = interpolate(&shape, &values, k) - interpolate(&shape, &prev, k);
                e[k] = -((a + grad_v[k] - grad_v_old[k]) * (1.0 / dt));
            }
        }
    }
    Ok((b, e, centroid))
}

/// Value of component `component` at a point given the shape values there.
fn interpolate(shape: &[f64], values: &[[Complex; 4]], component: usize) -> Complex {
    let mut sum = Complex::ZERO;
    for (a, &n) in shape.iter().enumerate() {
        sum += values[a][component] * n;
    }
    sum
}

/// Nodal `B`, `E` and `J` averaged from the element centroids.
fn nodal_fields(
    mesh: &EmMesh,
    properties: &EmProperties,
    u: &[Complex],
    u_prev: &[Complex],
    dt: f64,
    omega: f64,
) -> Result<NodalFields, EmError> {
    let per_node = dofs_per_node(properties);
    let nn = mesh.n_nodes();
    let mut b = vec![[Complex::ZERO; 3]; nn];
    let mut e = vec![[Complex::ZERO; 3]; nn];
    let mut count = vec![0.0f64; nn];
    for element in 0..mesh.n_elements() {
        let (be, ee, _) = centroid_fields(mesh, element, u, u_prev, dt, omega, per_node)?;
        for &n in &mesh.connectivity[element] {
            for k in 0..3 {
                b[n][k] += be[k];
                e[n][k] += ee[k];
            }
            count[n] += 1.0;
        }
    }
    for n in 0..nn {
        if count[n] > 0.0 {
            let inv = 1.0 / count[n];
            for k in 0..3 {
                b[n][k] = b[n][k] * inv;
                e[n][k] = e[n][k] * inv;
            }
        }
    }
    let j = e
        .iter()
        .map(|ei| {
            [
                ei[0] * properties.conductivity,
                ei[1] * properties.conductivity,
                ei[2] * properties.conductivity,
            ]
        })
        .collect();
    Ok(NodalFields { b, e, j })
}

/// Fields at the centroid of every element of a *real* solution vector.
///
/// `potential` is the `EmResult::potential` of a magnetostatic or transient
/// solution. Without the previous increment only `B` and the magnetic energy
/// density are available, so `electric_field`, `current_density` and
/// `joule_heating` are zero; use [`element_fields_increment`] to evaluate them
/// from a transient increment.
///
/// # Errors
/// Mesh errors or a potential vector of the wrong length.
pub fn element_fields(
    mesh: &EmMesh,
    properties: &EmProperties,
    potential: &[f64],
) -> Result<Vec<EmElementField>, EmError> {
    element_fields_increment(mesh, properties, potential, &[], 0.0)
}

/// Like [`element_fields`] but with the previous increment, so that the
/// electric field `E = -[(A - A_old) + (grad v - grad v_old)] / dt` and the
/// Joule heating `sigma |E|^2` of `../src/resultsem.f` are available.
///
/// # Errors
/// Mesh errors or vectors of the wrong length.
pub fn element_fields_increment(
    mesh: &EmMesh,
    properties: &EmProperties,
    potential: &[f64],
    previous: &[f64],
    dt: f64,
) -> Result<Vec<EmElementField>, EmError> {
    properties.validate()?;
    mesh.validate()?;
    let per_node = dofs_per_node(properties);
    if potential.len() != mesh.n_nodes() * per_node {
        return Err(EmError::BadOptions(
            "potential has the wrong length (expected n_nodes * dofs_per_node)",
        ));
    }
    if !previous.is_empty() && previous.len() != potential.len() {
        return Err(EmError::BadOptions(
            "previous potential has the wrong length (expected n_nodes * dofs_per_node)",
        ));
    }
    let u: Vec<Complex> = potential.iter().map(|&v| Complex::from_real(v)).collect();
    let u_prev: Vec<Complex> = previous.iter().map(|&v| Complex::from_real(v)).collect();
    let mut out = Vec::with_capacity(mesh.n_elements());
    for element in 0..mesh.n_elements() {
        let (b, e, centroid) = centroid_fields(mesh, element, &u, &u_prev, dt, 0.0, per_node)?;
        let br = [b[0].re, b[1].re, b[2].re];
        let er = [e[0].re, e[1].re, e[2].re];
        let energy =
            (br[0] * br[0] + br[1] * br[1] + br[2] * br[2]) / (2.0 * properties.permeability);
        let joule = properties.conductivity * (er[0] * er[0] + er[1] * er[1] + er[2] * er[2]);
        out.push(EmElementField {
            element,
            centroid,
            flux_density: br,
            electric_field: er,
            current_density: [
                properties.conductivity * er[0],
                properties.conductivity * er[1],
                properties.conductivity * er[2],
            ],
            magnetic_energy_density: energy,
            joule_heating: joule,
        });
    }
    Ok(out)
}

/// Magnetic energy `int |B|^2 / (2 mu) dV` of a real solution.
///
/// This is the quantity of `../src/magneticenergy.f` (`nmethod != 2` branch);
/// the integration runs over the quadrature points of every element, like the
/// original.
///
/// # Errors
/// Mesh errors or a potential vector of the wrong length.
pub fn magnetic_energy(
    mesh: &EmMesh,
    properties: &EmProperties,
    potential: &[f64],
) -> Result<f64, EmError> {
    properties.validate()?;
    mesh.validate()?;
    let per_node = dofs_per_node(properties);
    if potential.len() != mesh.n_nodes() * per_node {
        return Err(EmError::BadOptions(
            "potential has the wrong length (expected n_nodes * dofs_per_node)",
        ));
    }
    let u: Vec<Complex> = potential.iter().map(|&v| Complex::from_real(v)).collect();
    let mut total = 0.0;
    for element in 0..mesh.n_elements() {
        let etype = &mesh.etypes[element];
        let kind = solid_shape(etype).ok_or_else(|| EmError::UnsupportedElement {
            element,
            etype: etype.clone(),
        })?;
        let coords: Vec<[f64; 3]> = mesh.connectivity[element]
            .iter()
            .map(|&n| mesh.coords[n])
            .collect();
        let values = element_values(mesh, element, &u, per_node);
        for q in crate::mesh::rule(etype) {
            let (sv, dndx, det) = shape_at(element, kind, &coords, q.point)?;
            let mut grad = [[0.0f64; 3]; 3];
            for (a, g) in dndx.iter().enumerate() {
                for k in 0..3 {
                    for i in 0..3 {
                        grad[k][i] += g[k] * values[a][i].re;
                    }
                }
            }
            let bx = grad[1][2] - grad[2][1];
            let by = grad[2][0] - grad[0][2];
            let bz = grad[0][1] - grad[1][0];
            let w = det * q.weight;
            total += w * (bx * bx + by * by + bz * bz) / (2.0 * properties.permeability);
            let _ = sv;
        }
    }
    Ok(total)
}
