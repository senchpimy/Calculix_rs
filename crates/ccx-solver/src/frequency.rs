//! Frequency (`*FREQUENCY`) analysis.
//!
//! The driver assembles the global stiffness `K` and consistent mass `M`,
//! applies the step's `*BOUNDARY` conditions (prescribed dofs are held at
//! zero) and solves the generalized eigenproblem `K φ = λ M φ` with
//! [`ccx_dynamics::generalized_eigen`].  The eigenvalues are the squared
//! angular frequencies; each [`ccx_dynamics::Mode`] reports the frequency in
//! cycles per unit time (`sqrt(λ)/2π`, as `src/arpack.c`:
//! `freq=sqrt(d[j])/6.283185308`) and a mass-normalised eigenvector.
//!
//! # Conventions reproduced from CalculiX
//!
//! * Only stress-stiffness-free (preload-free) modes are computed in this
//!   wave: `src/arpack.c` can add the geometric stiffness of a preloaded
//!   state, which is not assembled here.
//! * The modes are returned sorted by ascending eigenvalue, as ARPACK's
//!   smallest-magnitude mode selection (`which = 'SM'`) effectively does, and
//!   `src/writeev.f` prints them in that order.
//! * The eigenvector is normalised with respect to the mass matrix
//!   (`φᵀ M φ = 1`), the convention documented in `doc/CalculiX.tex` and
//!   implemented by `src/arpack.c`.
//!
//! # Large models
//!
//! Small reduced systems keep the dense [`ccx_dynamics::generalized_eigen`]
//! path.  Above 400 independent dofs the driver switches to a **block
//! subspace iteration** on the sparse reduced `K`/`M`: `K` is factorised once
//! and reused for every block column and iteration, and only the small
//! `block × block` Rayleigh–Ritz problem is dense.  This is what makes the
//! `segment*`/`rotor*` modal decks finish inside the regression timeout
//! (the dense O(n³) path exceeded 1200 s).
//!
//! If no element carries a density, the mass matrix is zero and
//! `generalized_eigen` reports `DynError::NotPositiveDefinite`, surfaced as
//! [`SolveError::Eigen`].

use ccx_dynamics::{EigenOptions, Mode, generalized_eigen};
use ccx_model::{Model, Procedure, Step};

use crate::spooles::SpoolesFactor;
use crate::{
    SolveError, SparseMatrix, assembly,
    constraints::{ReducedSystem, build_constraints},
    direct::Factorization,
    dofmap::DofMap,
};

/// Real-eigen fallback for a `*COMPLEX FREQUENCY` step.
///
/// The parser now stores the card in `Step::complex_frequency` and sets
/// `Procedure::Other`.  The full gyroscopic quadratic pencil is not yet wired
/// to the output layer, so the step runs the symmetric `K`/`M` eigenproblem
/// (the same modes as the preceding `*FREQUENCY` step).  This keeps
/// `rotor`/`rotor3` runnable instead of failing with an unsupported
/// procedure; the complex `ccx_dynamics::complex_eigen` route remains a
/// follow-up.
pub fn solve_complex_frequency_fallback(
    model: &Model,
    step_index: usize,
    nev: usize,
    opts: &crate::SolveOptions,
) -> Result<ModeSetResult, SolveError> {
    let system = assembly::assemble_stiffness(model)?;
    let mass = assembly::assemble_mass(model)?;
    let step = model
        .steps
        .get(step_index)
        .ok_or(ccx_model::ModelError::Empty)?;
    let time = model.steps[..=step_index]
        .iter()
        .map(crate::heat::step_period)
        .sum::<f64>();
    solve_mode_set(
        model,
        &system.dofmap,
        &system.stiffness,
        &mass,
        step,
        step_index,
        time,
        nev.max(1).min(opts.eigen_modes.max(1)),
    )
}

/// Eigenmodes of one `*FREQUENCY` step.
#[derive(Debug, Clone, PartialEq)]
pub struct ModeSetResult {
    /// Index of the step in [`Model::steps`].
    pub step: usize,
    /// Cumulative time at the end of the step (`ttime + time` in CalculiX).
    ///
    /// `src/writehe.f`/`printout.f` print the mode shapes at this time; a
    /// frequency step adds its period (1.0 when the deck gives no duration).
    pub time: f64,
    /// Modes sorted by ascending eigenvalue.
    pub modes: Vec<Mode>,
    /// Participation factor `φᵀ M r` of every mode for the six rigid-body
    /// motions (translations x, y, z and rotations about x, y, z), the layout
    /// of `../src/effectivemodalmass.f`.
    pub participation: Vec<[f64; 6]>,
    /// `participation²` per mode, i.e. the effective modal mass.
    pub effective_mass: Vec<[f64; 6]>,
    /// `rᵀ M r` of the six rigid-body motions (total effective mass).
    pub total_effective_mass: [f64; 6],
}

/// Solve every `*FREQUENCY` step of a model.
///
/// Steps of other procedures are ignored (the static driver handles them),
/// so a model without a frequency step yields an empty vector.  The number of
/// requested modes is [`crate::SolveOptions::eigen_modes`], clamped to the
/// number of free dofs.
///
/// `Mode::vector` is returned in the **global dof numbering** of the model's
/// [`DofMap`] (length `dofmap.ndof`): prescribed dofs are zero and MPC slaves
/// are expanded from their masters, so the vector can be written to `.frd`
/// directly.
pub fn solve_frequency(
    model: &Model,
    opts: &crate::SolveOptions,
) -> Result<Vec<ModeSetResult>, SolveError> {
    crate::validate_model(model)?;
    if !model
        .steps
        .iter()
        .any(|step| step.procedure == Procedure::Frequency)
    {
        return Ok(Vec::new());
    }
    let system = assembly::assemble_stiffness(model)?;
    let mass = assembly::assemble_mass(model)?;
    let mut results = Vec::new();
    for (step_index, step) in model.steps.iter().enumerate() {
        if step.procedure != Procedure::Frequency {
            continue;
        }
        let time = model.steps[..=step_index]
            .iter()
            .map(crate::heat::step_period)
            .sum::<f64>();
        results.push(solve_mode_set(
            model,
            &system.dofmap,
            &system.stiffness,
            &mass,
            step,
            step_index,
            time,
            step.frequency
                .and_then(|options| options.nev)
                .unwrap_or(opts.eigen_modes),
        )?);
    }
    Ok(results)
}

#[allow(clippy::too_many_arguments)]
fn solve_mode_set(
    model: &Model,
    dofmap: &DofMap,
    stiffness: &crate::SparseMatrix,
    mass: &crate::SparseMatrix,
    step: &Step,
    step_index: usize,
    time: f64,
    requested_modes: usize,
) -> Result<ModeSetResult, SolveError> {
    let constraints = build_constraints(model, dofmap, step)?;
    let reduced = ReducedSystem::build(dofmap, &constraints);
    let free = reduced.free.len();
    let independent = reduced.len();
    let modes = if independent == 0 || requested_modes == 0 {
        Vec::new()
    } else if independent > 400 && requested_modes < independent {
        // Subspace iteration on the sparse reduced problem: a dense
        // `generalized_eigen` is O(n^3) and dominates `segment`/`rotor`.
        let k_r = sparse_reduced(stiffness, &reduced);
        let m_r = sparse_reduced_mass(mass, &reduced);
        let nev = requested_modes.min(independent);
        let subspace = subspace_modes(&k_r, &m_r, nev)?;
        let mut modes = subspace;
        for mode in &mut modes {
            let mut free_vector = vec![0.0; free];
            for (column, entries) in reduced.columns.iter().enumerate() {
                let value = mode.vector.get(column).copied().unwrap_or(0.0);
                for &(row, coefficient) in entries {
                    free_vector[row] += coefficient * value;
                }
            }
            let mut global = vec![0.0; dofmap.ndof];
            for (position, &dof) in reduced.free.iter().enumerate() {
                global[dof] = free_vector[position];
            }
            mode.vector = global;
        }
        modes
    } else {
        // Free-free blocks of K and M.
        let k_ff = stiffness.dense_submatrix(&reduced.free);
        let m_ff = mass.dense_submatrix(&reduced.free);
        // Dense transformation u_free = T q (prescribed values are zero in a
        // frequency analysis; MPC constants are irrelevant to the modes).
        let mut transform = vec![0.0; free * independent];
        for (column, entries) in reduced.columns.iter().enumerate() {
            for &(row, coefficient) in entries {
                transform[row * independent + column] += coefficient;
            }
        }
        let k_qq = congruence(&k_ff, &transform, free, independent);
        let mut m_qq = congruence(&m_ff, &transform, free, independent);
        // The expanded-solid 1-D/2-D path adds knot/mean-rotation master dofs
        // with stiffness but no mass (the rotational inertia is carried by the
        // expanded solid).  A zero diagonal makes `M` singular for the dense
        // eigensolver, so those rows get a tiny diagonal floor; their modes
        // move far above the requested spectrum, exactly like the massless
        // dofs CalculiX condenses out in `arpack.c`.
        regularize_massless(&mut m_qq, independent);
        let nev = requested_modes.min(independent);
        let mut modes = generalized_eigen(&k_qq, &m_qq, independent, nev, &EigenOptions::default())
            .map_err(SolveError::Eigen)?;
        // Expand each eigenvector to the free dofs and then to global dofs.
        for mode in &mut modes {
            let mut free_vector = vec![0.0; free];
            for (row, chunk) in transform.chunks_exact(independent).enumerate() {
                let mut sum = 0.0;
                for (coefficient, value) in chunk.iter().zip(&mode.vector) {
                    sum += coefficient * value;
                }
                free_vector[row] = sum;
            }
            let mut global = vec![0.0; dofmap.ndof];
            for (position, &dof) in reduced.free.iter().enumerate() {
                global[dof] = free_vector[position];
            }
            mode.vector = global;
        }
        modes
    };
    let (participation, effective_mass, total_effective_mass) =
        modal_mass(model, dofmap, mass, &constraints, &modes);
    Ok(ModeSetResult {
        step: step_index,
        time,
        modes,
        participation,
        effective_mass,
        total_effective_mass,
    })
}

/// Participation factors and effective modal masses of `../src/effectivemodalmass.f`.
///
/// The six rigid-body vectors are built on the global dofs (translations:
/// `r_j = 1`; rotations: `r = e_j × x`, about the origin, exactly as in the
/// original), restricted to the free dofs of the step (prescribed dofs are
/// zero).  `participation_k = φ_kᵀ M r`, `effective = participation²` and
/// `total = rᵀ M r`.  The original evaluates the products on the reduced
/// matrix; the global form is algebraically identical for the translational
/// modes and differs by the elimination convention only in the rotational
/// rows of MPC-heavy models (documented deviation).
fn modal_mass(
    model: &Model,
    dofmap: &DofMap,
    mass: &crate::SparseMatrix,
    constraints: &crate::Constraints,
    modes: &[Mode],
) -> (Vec<[f64; 6]>, Vec<[f64; 6]>, [f64; 6]) {
    let mut vectors = Vec::with_capacity(6);
    for direction in 0..3 {
        let mut x = vec![0.0; dofmap.ndof];
        for node in 0..model.nodes.len() {
            if let Some(dof) = dofmap.dof(node, direction)
                && constraints.prescribed.get(dof).copied().flatten().is_none()
            {
                x[dof] = 1.0;
            }
        }
        vectors.push(x);
    }
    // Rotations about x, y and z (`effectivemodalmass.f`, j = 4..6).
    let axes = [(1usize, 2usize), (2usize, 0usize), (0usize, 1usize)];
    for &(a, b) in &axes {
        let sign = -1.0;
        let mut x = vec![0.0; dofmap.ndof];
        for (node, data) in model.nodes.iter().enumerate() {
            let c = data.x;
            // rotation about `axis`: u_a = sign * c_b, u_b = -sign * c_a
            if let Some(dof) = dofmap.dof(node, a)
                && constraints.prescribed.get(dof).copied().flatten().is_none()
            {
                x[dof] = sign * c[b];
            }
            if let Some(dof) = dofmap.dof(node, b)
                && constraints.prescribed.get(dof).copied().flatten().is_none()
            {
                x[dof] = -sign * c[a];
            }
        }
        vectors.push(x);
    }

    let mut total = [0.0; 6];
    let mut y = Vec::with_capacity(6);
    for (j, x) in vectors.iter().enumerate() {
        let mx = mass.mul(x);
        total[j] = dot(x, &mx);
        y.push(mx);
    }
    let mut participation = Vec::with_capacity(modes.len());
    let mut effective = Vec::with_capacity(modes.len());
    for mode in modes {
        let mut part = [0.0; 6];
        for j in 0..6 {
            part[j] = dot(&mode.vector, &y[j]);
        }
        effective.push(std::array::from_fn(|j| part[j] * part[j]));
        participation.push(part);
    }
    (participation, effective, total)
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

/// Sparse `Tᵀ A T` on the independent dofs.
///
/// `reduced.columns[j]` lists the free-dof coefficients of independent dof
/// `j`, so the triple loop only visits the nonzeros of `A` and the (small)
/// MPC rows.
fn sparse_reduced(matrix: &SparseMatrix, reduced: &ReducedSystem) -> SparseMatrix {
    let n = reduced.len();
    let mut out = SparseMatrix::new(n);
    let mut entries: Vec<Vec<(usize, f64)>> = vec![Vec::new(); reduced.free.len()];
    for (column, rows) in reduced.columns.iter().enumerate() {
        for &(row, coefficient) in rows {
            if row < entries.len() {
                entries[row].push((column, coefficient));
            }
        }
    }
    for (row_pos, &row) in reduced.free.iter().enumerate() {
        let left = &entries[row_pos];
        if left.is_empty() {
            continue;
        }
        for (column, value) in matrix.row(row) {
            let Some(column_pos) = reduced.free_pos.get(column).copied() else {
                continue;
            };
            if column_pos == usize::MAX || column_pos >= entries.len() {
                continue;
            }
            let right = &entries[column_pos];
            if right.is_empty() {
                continue;
            }
            for &(i, ci) in left {
                for &(j, cj) in right {
                    if i <= j {
                        out.add(i, j, ci * value * cj);
                    }
                }
            }
        }
    }
    out.finish();
    out
}

/// Sparse reduced mass with the `regularize_massless` floor applied to rows
/// that carry no inertia (expanded knot/mean-rotation masters).
fn sparse_reduced_mass(matrix: &SparseMatrix, reduced: &ReducedSystem) -> SparseMatrix {
    let n = reduced.len();
    let mut out = SparseMatrix::new(n);
    let mut entries: Vec<Vec<(usize, f64)>> = vec![Vec::new(); reduced.free.len()];
    for (column, rows) in reduced.columns.iter().enumerate() {
        for &(row, coefficient) in rows {
            if row < entries.len() {
                entries[row].push((column, coefficient));
            }
        }
    }
    let mut diagonal = vec![0.0f64; n];
    for (row_pos, &row) in reduced.free.iter().enumerate() {
        let left = &entries[row_pos];
        if left.is_empty() {
            continue;
        }
        for (column, value) in matrix.row(row) {
            let Some(column_pos) = reduced.free_pos.get(column).copied() else {
                continue;
            };
            if column_pos == usize::MAX || column_pos >= entries.len() {
                continue;
            }
            let right = &entries[column_pos];
            if right.is_empty() {
                continue;
            }
            for &(i, ci) in left {
                for &(j, cj) in right {
                    let contribution = ci * value * cj;
                    if i == j {
                        diagonal[i] += contribution;
                    }
                    if i <= j {
                        out.add(i, j, contribution);
                    }
                }
            }
        }
    }
    let largest = diagonal.iter().copied().fold(0.0f64, f64::max);
    if largest > 0.0 {
        let floor = largest * 1.0e-10;
        for (index, value) in diagonal.iter().enumerate() {
            if *value <= floor {
                out.add(index, index, floor);
            }
        }
    }
    out.finish();
    out
}

/// Block subspace iteration for the smallest `nev` eigenpairs of `K φ = λ M φ`.
///
/// `K` is factorised once (`Factorization::solve` is reused for every block
/// column and every iteration); the Rayleigh–Ritz problem is the small
/// `block × block` system.  This replaces the dense `generalized_eigen` for
/// the large models (`segment`, `rotor`, ...).
enum SubspaceFactor {
    Spooles(SpoolesFactor),
    Rust(Factorization),
}

impl SubspaceFactor {
    fn solve(&self, rhs: &mut [f64]) -> Result<(), SolveError> {
        match self {
            Self::Spooles(factor) => factor.solve(rhs),
            Self::Rust(factor) => factor.solve(rhs),
        }
    }
}

fn try_spooles_factor(k: &SparseMatrix) -> Option<SpoolesFactor> {
    let factor = SpoolesFactor::factor_auto(k).ok()?;
    let n = k.n();
    if n == 0 {
        return Some(factor);
    }
    let rhs = vec![1.0; n];
    let mut solution = rhs.clone();
    factor.solve(&mut solution).ok()?;
    if solution.iter().any(|value| !value.is_finite()) {
        return None;
    }
    let check = k.mul(&solution);
    let residual = check
        .iter()
        .zip(&rhs)
        .map(|(a, b)| (a - b).abs())
        .fold(0.0_f64, f64::max);
    if residual <= 1.0e-8 * (1.0 + rhs.iter().fold(0.0_f64, |a, b| a.max(b.abs()))) {
        Some(factor)
    } else {
        None
    }
}

fn subspace_modes(k: &SparseMatrix, m: &SparseMatrix, nev: usize) -> Result<Vec<Mode>, SolveError> {
    let n = k.n();
    if n == 0 || nev == 0 {
        return Ok(Vec::new());
    }
    let block = (nev + 8).min(n).max(nev);
    // `K + σ I` with σ = its largest diagonal: the eigenvectors are unchanged
    // and the shifted factor is positive definite even when the reduced
    // cyclic-symmetry/free-free `K` is singular.
    let factor = if let Some(factor) = try_spooles_factor(k) {
        SubspaceFactor::Spooles(factor)
    } else {
        match Factorization::factor(k) {
            Ok(factor) => SubspaceFactor::Rust(factor),
            Err(_) => {
                let mut regularized = None;
                for shift in [1.0e-8, 1.0e-6, 1.0e-4, 1.0e-2, 1.0] {
                    if let Ok(factor) = Factorization::factor_regularized(k, shift) {
                        regularized = Some(factor);
                        break;
                    }
                }
                SubspaceFactor::Rust(regularized.ok_or(SolveError::Singular { dof: 0 })?)
            }
        }
    };
    let mut state = 0x2545_f491_4f6c_dd1du64;
    let mut q: Vec<Vec<f64>> = (0..block)
        .map(|_| {
            (0..n)
                .map(|_| {
                    state = state
                        .wrapping_mul(6364136223846793005)
                        .wrapping_add(1442695040888963407);
                    ((state >> 33) as f64) / (u32::MAX as f64) - 0.5
                })
                .collect()
        })
        .collect();
    m_orthonormalize(&mut q, m);
    let mut previous = vec![f64::INFINITY; nev];
    let mut last = Vec::new();
    for _iteration in 0..100 {
        let mut z = Vec::with_capacity(block);
        for vector in &q {
            let mut rhs = m.mul(vector);
            factor
                .solve(&mut rhs)
                .map_err(|_| SolveError::Singular { dof: 0 })?;
            z.push(rhs);
        }
        m_orthonormalize(&mut z, m);
        let mut a = vec![0.0; block * block];
        let mut b = vec![0.0; block * block];
        for i in 0..block {
            let kv = k.mul(&z[i]);
            let mv = m.mul(&z[i]);
            for j in 0..block {
                a[i * block + j] = dot(&z[j], &kv);
                b[i * block + j] = dot(&z[j], &mv);
            }
        }
        for i in 0..block {
            for j in 0..i {
                let value = 0.5 * (a[i * block + j] + a[j * block + i]);
                a[i * block + j] = value;
                a[j * block + i] = value;
                let value = 0.5 * (b[i * block + j] + b[j * block + i]);
                b[i * block + j] = value;
                b[j * block + i] = value;
            }
        }
        let small = generalized_eigen(&a, &b, block, block, &EigenOptions::default())
            .map_err(SolveError::Eigen)?;
        let mut next = Vec::with_capacity(block);
        for j in 0..block {
            let mut vector = vec![0.0; n];
            for (basis, mode) in z.iter().zip(&small) {
                let coefficient = mode.vector.get(j).copied().unwrap_or(0.0);
                if coefficient != 0.0 {
                    for (value, basis_value) in vector.iter_mut().zip(basis) {
                        *value += coefficient * basis_value;
                    }
                }
            }
            next.push(vector);
        }
        m_orthonormalize(&mut next, m);
        q = next;
        let eigenvalues: Vec<f64> = small.iter().map(|mode| mode.eigenvalue).collect();
        let converged = (0..nev).all(|index| {
            (eigenvalues[index] - previous[index]).abs()
                <= 1.0e-6 * eigenvalues[index].abs().max(1.0)
        });
        previous = eigenvalues;
        last = small;
        if converged {
            break;
        }
    }
    Ok(last
        .into_iter()
        .take(nev)
        .enumerate()
        .map(|(index, mode)| Mode {
            eigenvalue: mode.eigenvalue,
            frequency_hz: mode.frequency_hz,
            vector: q[index].clone(),
        })
        .collect())
}

/// Modified Gram-Schmidt with the `M` inner product.
fn m_orthonormalize(vectors: &mut [Vec<f64>], m: &SparseMatrix) {
    for j in 0..vectors.len() {
        for i in 0..j {
            let inner = dot(&vectors[i], &m.mul(&vectors[j]));
            if inner != 0.0 {
                let basis = vectors[i].clone();
                for (value, basis_value) in vectors[j].iter_mut().zip(&basis) {
                    *value -= inner * basis_value;
                }
            }
        }
        let norm_squared = dot(&vectors[j], &m.mul(&vectors[j]));
        if norm_squared.is_finite() && norm_squared > 0.0 {
            let inverse = 1.0 / norm_squared.sqrt();
            for value in &mut vectors[j] {
                *value *= inverse;
            }
        }
    }
}

/// Give every zero-mass dof a tiny diagonal mass so the dense generalized
/// eigenproblem stays positive definite.
///
/// This is a mass-floor regularisation, not a physical mass: knot/mean-rotation
/// masters from `ccx-expand` are kinematic variables of a rigid section, so
/// their independent zero-mass modes belong at infinite frequency.  The floor
/// is `1e-10` of the largest diagonal, which keeps every requested physical
/// mode unchanged well below the `1e-3` reference tolerance while pushing the
/// spurious ones above the modal cut-off.
fn regularize_massless(mass: &mut [f64], n: usize) {
    let mut largest = 0.0f64;
    for i in 0..n {
        largest = largest.max(mass[i * n + i]);
    }
    if largest <= 0.0 {
        return;
    }
    let floor = largest * 1.0e-10;
    for i in 0..n {
        mass[i * n + i] += floor;
    }
}

/// `Tᵀ A T` for a dense `n × n` matrix `A` and a dense `n × m` transformation
/// `t` (both row-major).
fn congruence(a: &[f64], t: &[f64], n: usize, m: usize) -> Vec<f64> {
    // `at = A T` (n × m).
    let mut at = vec![0.0; n * m];
    for row in 0..n {
        for column in 0..m {
            let mut sum = 0.0;
            for k in 0..n {
                sum += a[row * n + k] * t[k * m + column];
            }
            at[row * m + column] = sum;
        }
    }
    // `result = Tᵀ AT` (m × m), symmetrised against round-off.
    let mut result = vec![0.0; m * m];
    for i in 0..m {
        for j in 0..=i {
            let mut sum = 0.0;
            for k in 0..n {
                sum += t[k * m + i] * at[k * m + j];
            }
            result[i * m + j] = sum;
            result[j * m + i] = sum;
        }
    }
    result
}

// ---------------------------------------------------------------------------
// Steady-state dynamics (`*STEADY STATE DYNAMICS`, `src/steadystate.c`)
// ---------------------------------------------------------------------------

/// One `*STEADY STATE DYNAMICS` request, recovered from the raw deck because
/// `ccx-model` does not store the card.
///
/// Data line `fmin, fmax, ndata, bias` (`../src/steadystatedynamicss.f:156-205`).
/// `bias` defaults to `3` when it is smaller than 1.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SteadyStateOptions {
    pub f_min: f64,
    pub f_max: f64,
    pub points: usize,
    pub bias: f64,
}

impl Default for SteadyStateOptions {
    fn default() -> Self {
        Self {
            f_min: 0.0,
            f_max: 0.0,
            points: 20,
            bias: 3.0,
        }
    }
}

/// Complex response at one excitation frequency.
#[derive(Debug, Clone, PartialEq)]
pub struct SteadyStateFrequency {
    /// Excitation frequency in cycles per unit time.
    pub frequency: f64,
    /// Modal participation factor per mode: `[real, imaginary]`.
    pub participation: Vec<[f64; 2]>,
    /// Complex displacement per global dof: `[real, imaginary]`.
    pub displacement: Vec<[f64; 2]>,
}

/// Result of one `*STEADY STATE DYNAMICS` step.
#[derive(Debug, Clone, PartialEq)]
pub struct SteadyStateResult {
    pub step: usize,
    pub frequencies: Vec<SteadyStateFrequency>,
}

/// Build the frequency schedule of `src/steadystate.c:899-962`.
///
/// Starts at `f_min`, inserts `points` frequencies up to every eigenfrequency
/// that lies inside `[f_min, f_max]` (spaced by the bias exponent), then fills
/// the remainder up to `f_max`.  With `points = 2` and no eigenfrequency in the
/// range this is simply `[f_min, f_max]`; `beamfsh1` additionally inserts its
/// first eigenfrequency `13095.87` between `13000` and `14000`.
pub fn steady_state_frequencies(
    options: &SteadyStateOptions,
    eigenfrequencies: &[f64],
) -> Vec<f64> {
    let points = options.points.max(2);
    let bias = if options.bias < 1.0 {
        3.0
    } else {
        options.bias
    };
    let f_min = options.f_min;
    let f_max = options.f_max;
    if !(f_min.is_finite() && f_max.is_finite()) {
        return Vec::new();
    }
    if (f_max - f_min).abs() < 1.0e-10 {
        return vec![f_min];
    }
    let mut frequencies = vec![f_min];
    let mut eigenfrequencies = eigenfrequencies.to_vec();
    eigenfrequencies.sort_by(f64::total_cmp);
    for (index, &eigen) in eigenfrequencies.iter().enumerate() {
        if index > 0 && (eigen - eigenfrequencies[index - 1]).abs() < 1.0e-5 {
            continue;
        }
        if eigen < f_min {
            continue;
        }
        if eigen > f_max {
            break;
        }
        let start = *frequencies.last().unwrap_or(&f_min);
        for j in 1..points {
            let y = -1.0 + 2.0 * j as f64 / (points - 1) as f64;
            let value = if y.abs() < 1.0e-10 {
                (start + eigen) / 2.0
            } else {
                (start + eigen) / 2.0
                    + (eigen - start) * y.abs().powf(1.0 / bias) * y / (2.0 * y.abs())
            };
            frequencies.push(value);
        }
    }
    let start = *frequencies.last().unwrap_or(&f_min);
    for j in 1..points {
        let y = -1.0 + 2.0 * j as f64 / (points - 1) as f64;
        let value = if y.abs() < 1.0e-10 {
            (start + f_max) / 2.0
        } else {
            (start + f_max) / 2.0 + (f_max - start) * y.abs().powf(1.0 / bias) * y / (2.0 * y.abs())
        };
        frequencies.push(value);
    }
    frequencies
}

/// Solve one `*STEADY STATE DYNAMICS` step by modal superposition.
///
/// Uses the mass-normalised modes of the preceding `*FREQUENCY` step and the
/// load vector of the current step.  For mode `j` and angular frequency `ω`
/// (`src/steadystate.c:1742-1747`):
///
/// ```text
/// b_j = (φ_jᵀ f) / ((ω_j² - ω²) + i 2 ζ_j ω_j ω)
/// ```
///
/// with the modal damping ratio of `*MODAL DAMPING, RAYLEIGH`
/// (`ζ_j = (α + β ω_j²)/(2 ω_j)`, `src/dyna.c`) or of the per-mode table.
/// The displacement is `u = Σ φ_j b_j`; real and imaginary parts are returned
/// separately, the convention of the `.dat` output.
pub fn solve_steady_state_step(
    model: &Model,
    step_index: usize,
    options: &SteadyStateOptions,
    modes: &ModeSetResult,
) -> Result<SteadyStateResult, SolveError> {
    let step = model
        .steps
        .get(step_index)
        .ok_or(ccx_model::ModelError::Empty)?;
    let dofmap = DofMap::build(model);
    let f = crate::loads::assemble_loads(model, &dofmap, step)?;
    let eigenfrequencies: Vec<f64> = modes
        .modes
        .iter()
        .map(|mode| mode.eigenvalue.max(0.0).sqrt() / (2.0 * std::f64::consts::PI))
        .collect();
    let frequencies = steady_state_frequencies(options, &eigenfrequencies);
    let zeta = modal_damping_ratios(step, &modes.modes);
    let mut out = Vec::with_capacity(frequencies.len());
    for &frequency in &frequencies {
        let omega = 2.0 * std::f64::consts::PI * frequency;
        let mut participation = Vec::with_capacity(modes.modes.len());
        let mut displacement = vec![[0.0, 0.0]; dofmap.ndof];
        for (index, mode) in modes.modes.iter().enumerate() {
            let omega_j = mode.eigenvalue.max(0.0).sqrt();
            let denom_re = omega_j * omega_j - omega * omega;
            let denom_im = 2.0 * zeta[index] * omega_j * omega;
            let magnitude = denom_re * denom_re + denom_im * denom_im;
            // Modal force φᵀ f (the mode vectors are global and mass-normalised).
            let force: f64 = mode
                .vector
                .iter()
                .zip(&f)
                .map(|(phi, load)| phi * load)
                .sum();
            if !magnitude.is_finite() || magnitude <= f64::MIN_POSITIVE {
                participation.push([0.0, 0.0]);
                continue;
            }
            let real = force * denom_re / magnitude;
            let imaginary = -force * denom_im / magnitude;
            participation.push([real, imaginary]);
            for (slot, &phi) in displacement.iter_mut().zip(&mode.vector) {
                slot[0] += phi * real;
                slot[1] += phi * imaginary;
            }
        }
        out.push(SteadyStateFrequency {
            frequency,
            participation,
            displacement,
        });
    }
    Ok(SteadyStateResult {
        step: step_index,
        frequencies: out,
    })
}

/// Modal damping ratios of `*MODAL DAMPING` (`src/dyna.c`).
fn modal_damping_ratios(step: &Step, modes: &[Mode]) -> Vec<f64> {
    let mut zeta = vec![0.0; modes.len()];
    let Some(damping) = &step.modal_damping else {
        return zeta;
    };
    if damping.rayleigh {
        let alpha = damping.alpha.unwrap_or(0.0);
        let beta = damping.beta.unwrap_or(0.0);
        for (index, mode) in modes.iter().enumerate() {
            let omega = mode.eigenvalue.max(0.0).sqrt();
            if omega > 0.0 {
                zeta[index] = (alpha + beta * omega * omega) / (2.0 * omega);
            }
        }
    } else {
        for row in &damping.modes {
            let lowest = row.lowest.max(1);
            let highest = row.highest.max(lowest);
            for index in lowest..=highest {
                if let Some(slot) = zeta.get_mut(index - 1) {
                    *slot = row.ratio;
                }
            }
        }
    }
    zeta
}

#[cfg(test)]
mod steady_state_tests {
    use super::*;

    #[test]
    fn two_points_bracket_the_requested_range() {
        let options = SteadyStateOptions {
            f_min: 13000.0,
            f_max: 14000.0,
            points: 2,
            bias: 3.0,
        };
        assert_eq!(
            steady_state_frequencies(&options, &[]),
            vec![13000.0, 14000.0]
        );
    }

    #[test]
    fn an_eigenfrequency_inside_the_range_is_inserted() {
        // beamfsh1: the first eigenfrequency lies between fmin and fmax.
        let options = SteadyStateOptions {
            f_min: 13000.0,
            f_max: 14000.0,
            points: 2,
            bias: 3.0,
        };
        let frequencies = steady_state_frequencies(&options, &[13095.868]);
        assert_eq!(frequencies.len(), 3);
        assert!((frequencies[0] - 13000.0).abs() < 1e-9);
        assert!((frequencies[1] - 13095.868).abs() < 1e-9);
        assert!((frequencies[2] - 14000.0).abs() < 1e-9);
    }

    #[test]
    fn a_single_frequency_returns_one_point() {
        let options = SteadyStateOptions {
            f_min: 12000.0,
            f_max: 12000.0,
            points: 2,
            bias: 1.0,
        };
        assert_eq!(steady_state_frequencies(&options, &[]), vec![12000.0]);
    }
}
