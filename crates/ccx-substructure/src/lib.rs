//! Substructure and superelement support for the CalculiX Rust port.
//!
//! This crate implements the mathematical core behind CalculiX's
//! `*SUBSTRUCTURE GENERATE` / `*MATRIX ASSEMBLE` workflow
//! (`doc/CalculiX.tex` §"Substructure Generation",
//! §"Substructure (Superelement)").
//!
//! # Reduction
//!
//! A model is split into interface (boundary, subscript `b`) and internal
//! (subscript `i`) degrees of freedom.  The full system is
//!
//! ```text
//! [ K_bb  K_bi ] [ u_b ]   [ f_b ]
//! [ K_ib  K_ii ] [ u_i ] = [ f_i ].
//! ```
//!
//! **Static condensation (Guyan).**  Setting `f_i = 0` gives
//! `u_i = -K_ii⁻¹ K_ib u_b`, hence
//!
//! ```text
//! T = [ -K_ii⁻¹ K_ib ]   ,   K_r = Tᵀ K T = K_bb - K_bi K_ii⁻¹ K_ib
//!     [      I       ]
//! ```
//!
//! and `M_r = Tᵀ M T` when a mass matrix is supplied.  This is exactly the
//! procedure described in `doc/CalculiX.tex` for `*SUBSTRUCTURE GENERATE`:
//! "The stiffness matrix is obtained by successively applying a unit
//! displacement to one of the retained nodes in one global direction while
//! setting all other displacement values in the retained nodes to zero."
//! Only the stiffness matrix is stored by CalculiX
//! (`src/writesubmatrix.f`, `src/matrix2userelem.f`); the mass matrix is
//! optional here and is used for a Guyan (mass-weighted) reduction.
//!
//! **Craig-Bampton.**  The internal displacement field is enriched with the
//! fixed-interface eigenmodes `Φ` of `K_ii Φ = M_ii Φ Λ`, mass-normalised so
//! that `Φᵀ M_ii Φ = I` (CalculiX's eigenmode convention, see
//! [`crate::eigen`]):
//!
//! ```text
//! T = [ Ψ  Φ ]   ,   Ψ = -K_ii⁻¹ K_ib
//!     [ 0  I ]   (block layout: internal rows above, interface rows below)
//! ```
//!
//! so `K_r` contains `diag(Λ)` in its modal block and
//! `K*_bb = K_bb - K_bi K_ii⁻¹ K_ib` in its interface block, and
//! `M_r = Tᵀ M T` is computed directly from the projection.  The internal
//! eigenvalues are returned in [`ReducedModel::eigenvalues`].
//!
//! **Recovery.**  Displacements are recovered with `u = T q`
//! ([`recover`]), where `q` are the reduced degrees of freedom.
//!
//! # Conventions reproduced from CalculiX
//!
//! * The retained (interface) degrees of freedom keep the order supplied by
//!   the caller.  `*RETAINED NODAL DOFS` explicitly forbids sorting:
//!   "It is not possible to request a sorting of the degrees of freedom
//!   entered. The entries in the substructure stiffness matrix are in the
//!   order introduced by the user." (`doc/CalculiX.tex`).
//! * Degrees of freedom are 0-based `usize` indices into the global dense
//!   matrix, unlike the 1-based node/dof pairs of `*MATRIX ASSEMBLE`
//!   (`src/mafillsmmatrix.f`).  The caller converts.
//! * Internal modes are mass-normalised (`φᵀ M φ = 1`) and returned sorted by
//!   ascending eigenvalue, with the frequency relation `f = √λ / 2π` from
//!   `src/arpack.c`.
//!
//! # Complexity and performance
//!
//! All matrices are dense row-major `Vec<f64>`, and every reduction forms the
//! `n x n` full matrices and the `n x r` transformation explicitly.
//!
//! * `guyan` / `reduce` with `Static`: `O(ni³ + ni²·nb + n²·nb)` time
//!   (`ni` internal, `nb` retained dofs) and `O(n²)` memory.  The cubic term
//!   is the LU factorisation of `K_ii`; the transformation and projection
//!   only touch the retained columns.
//! * `craig_bampton`: the same condensation plus the fixed-interface
//!   eigenproblem `O(sweeps·ni³)`.  The cyclic Jacobi solver computes all
//!   `ni` eigenpairs even when fewer are requested, which is the dominant
//!   cost for large internal partitions.
//! * `recover`: `O(n·r)`.
//!
//! Measured on this port (release, including the independent dense
//! reference in the tests): a 720-dof `substructure`-sized condensation
//! takes ~0.13 s, a 1000-dof one ~0.20 s, and a Craig-Bampton reduction with
//! 300 internal dofs (302-node bar) ~0.8 s.  The debug test profile is about
//! 10-20x slower because of the unoptimised cubic loops.
//!
//! The dense kernels are adequate for the small superelements handled by
//! CalculiX (the original format even limits a superelement to 256 nodes per
//! interface, `doc/CalculiX.tex`) but not for plant-size models
//! (`src/mafillsmmatrix.f` uses sparse skyline storage).  The hot loops
//! (`project`, the LU factorisation and the `L⁻¹ K L⁻ᵀ` reduction of the
//! eigenproblem) use row-major triangular solves rather than explicit
//! inverse matrices.  [`check_orthogonality`] can only inspect the data
//! stored in [`ReducedModel`]; it cannot re-form `Tᵀ K T` without the
//! original matrices (see its documentation).

#![forbid(unsafe_code)]

mod dense;
mod eigen;

use thiserror::Error;

use dense::{column, gather, lu_factor, lu_solve, project, symmetrize, validate_symmetric};

/// Reduction method selected by [`SubstructOptions`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ReductionMethod {
    /// Static condensation of stiffness (and optionally mass) onto the
    /// interface, `K_r = K_bb - K_bi K_ii⁻¹ K_ib`.
    Guyan,
    /// Craig-Bampton reduction with `modes` fixed-interface internal modes.
    CraigBampton,
    /// Stiffness-only static condensation: the mass matrix is ignored.
    ///
    /// This is the `*SUBSTRUCTURE GENERATE` use case, where CalculiX writes
    /// only the condensed stiffness to the `.mtx` file
    /// (`src/substructurematrixoutputs.f`, `src/writesubmatrix.f`).
    Static,
}

/// Options for the convenience entry point [`reduce`].
#[derive(Debug, Clone, PartialEq)]
pub struct SubstructOptions {
    /// Reduction method.
    pub method: ReductionMethod,
    /// Number of internal modes (only used by [`ReductionMethod::CraigBampton`]).
    pub modes: usize,
    /// Interface degrees of freedom (0-based), in the order to retain.
    pub interface: Vec<usize>,
}

/// A reduced (superelement) model.
///
/// The reduced basis is
///
/// * `retained.len()` interface degrees of freedom, in the same order as
///   `retained`, followed by
/// * `eigenvalues.len()` internal Craig-Bampton modes (zero for Guyan/Static).
///
/// Matrices are row-major with `n_reduced × n_reduced` entries; the
/// transformation is `n_full × n_reduced`.
#[derive(Debug, Clone, PartialEq)]
pub struct ReducedModel {
    /// Number of degrees of freedom in the full model.
    pub n_full: usize,
    /// Condensed stiffness matrix, row-major `n_reduced x n_reduced`.
    pub k: Vec<f64>,
    /// Condensed mass matrix, row-major `n_reduced x n_reduced`, when the
    /// caller supplied a mass matrix (or Craig-Bampton was used).
    pub m: Option<Vec<f64>>,
    /// Transformation `T`, row-major `n_full x n_reduced`.
    pub transform: Vec<f64>,
    /// Interface degrees of freedom (0-based), in retained order.
    pub retained: Vec<usize>,
    /// Internal eigenvalues `λ = ω²` for Craig-Bampton; `None` otherwise.
    /// They are sorted ascending and mass-normalised.
    pub eigenvalues: Option<Vec<f64>>,
}

impl ReducedModel {
    /// Number of columns of the transformation / order of the reduced system.
    pub fn n_reduced(&self) -> usize {
        self.retained.len() + self.eigenvalues.as_ref().map_or(0, Vec::len)
    }
}

/// Errors returned by the substructure routines.
#[derive(Debug, Clone, PartialEq, Error)]
pub enum SubstructureError {
    /// The stiffness matrix is empty.
    #[error("stiffness matrix is empty")]
    EmptySystem,
    /// The supplied matrix length is not a perfect square.
    #[error("matrix {matrix} is not square: {len} entries")]
    NotSquare {
        /// Matrix name.
        matrix: &'static str,
        /// Number of supplied entries.
        len: usize,
    },
    /// A matrix or vector has the wrong number of entries.
    #[error("dimension mismatch in {name}: expected {expected}, got {got}")]
    DimensionMismatch {
        /// Object name.
        name: &'static str,
        /// Expected number of entries.
        expected: usize,
        /// Supplied number of entries.
        got: usize,
    },
    /// A matrix entry is not finite.
    #[error("matrix {matrix} contains a non-finite value at index {index}")]
    NonFinite {
        /// Matrix name.
        matrix: &'static str,
        /// Flat row-major index.
        index: usize,
    },
    /// A matrix that must be symmetric is not.
    #[error("matrix {matrix} is not symmetric at ({row}, {col})")]
    NotSymmetric {
        /// Matrix name.
        matrix: &'static str,
        /// Row index of the offending entry.
        row: usize,
        /// Column index of the offending entry.
        col: usize,
    },
    /// No interface degrees of freedom were given.
    #[error("the interface degree-of-freedom list is empty")]
    EmptyInterface,
    /// The interface list contains the same degree of freedom twice.
    #[error("interface degree of freedom {dof} is listed more than once")]
    DuplicateInterface {
        /// Repeated degree of freedom.
        dof: usize,
    },
    /// An interface degree of freedom is outside the full system.
    #[error("interface degree of freedom {dof} is out of range for {n} dofs")]
    InterfaceOutOfRange {
        /// Offending degree of freedom.
        dof: usize,
        /// Size of the full system.
        n: usize,
    },
    /// Craig-Bampton was requested without a mass matrix.
    #[error("Craig-Bampton reduction requires a mass matrix")]
    MassRequired,
    /// The internal stiffness block is singular.
    #[error("matrix {matrix} is singular at dof {dof}")]
    SingularMatrix {
        /// Matrix name.
        matrix: &'static str,
        /// Pivot where the factorisation failed.
        dof: usize,
    },
    /// More internal modes were requested than internal degrees of freedom.
    #[error("requested {requested} internal modes but only {available} are available")]
    TooManyModes {
        /// Requested number of modes.
        requested: usize,
        /// Number of internal degrees of freedom.
        available: usize,
    },
    /// A matrix that must be positive definite is not.
    #[error("matrix {matrix} is not positive definite at dof {dof} (pivot {pivot:e})")]
    NotPositiveDefinite {
        /// Matrix name.
        matrix: &'static str,
        /// Pivot index.
        dof: usize,
        /// Offending pivot value.
        pivot: f64,
    },
    /// The stiffness matrix is indefinite.
    #[error("stiffness matrix is indefinite: eigenvalue {eigenvalue:e}")]
    IndefiniteStiffness {
        /// Significantly negative eigenvalue.
        eigenvalue: f64,
    },
    /// The Jacobi iteration did not converge.
    #[error("eigenvalue iteration did not converge after {sweeps} sweeps (residual {residual:e})")]
    EigenNotConverged {
        /// Sweeps performed.
        sweeps: usize,
        /// Final off-diagonal residual.
        residual: f64,
    },
    /// The tolerance passed to [`check_orthogonality`] is invalid.
    #[error("invalid tolerance {tolerance:e}")]
    InvalidTolerance {
        /// Rejected tolerance.
        tolerance: f64,
    },
    /// A [`ReducedModel`] is internally inconsistent.
    #[error("inconsistent reduced model: {what} has {got} entries, expected {expected}")]
    InconsistentModel {
        /// Inconsistent field.
        what: &'static str,
        /// Expected number of entries.
        expected: usize,
        /// Actual number of entries.
        got: usize,
    },
    /// The reduced displacement vector has the wrong length.
    #[error("reduced displacement vector has {got} entries, expected {expected}")]
    ReducedVectorLength {
        /// Expected number of entries.
        expected: usize,
        /// Supplied number of entries.
        got: usize,
    },
}

/// Interface/internal partition of the degrees of freedom.
struct Partition {
    boundary: Vec<usize>,
    internal: Vec<usize>,
}

/// Determine the size of a square row-major matrix.
fn square_dimension(matrix: &'static str, a: &[f64]) -> Result<usize, SubstructureError> {
    if a.is_empty() {
        return Err(SubstructureError::EmptySystem);
    }
    let n = a.len().isqrt();
    if n * n != a.len() {
        return Err(SubstructureError::NotSquare {
            matrix,
            len: a.len(),
        });
    }
    Ok(n)
}

/// Split the degrees of freedom into interface (caller order) and internal
/// (ascending) sets, rejecting empty, duplicated or out-of-range entries.
fn partition(n: usize, interface: &[usize]) -> Result<Partition, SubstructureError> {
    if interface.is_empty() {
        return Err(SubstructureError::EmptyInterface);
    }
    let mut is_boundary = vec![false; n];
    let mut boundary = Vec::with_capacity(interface.len());
    for &dof in interface {
        if dof >= n {
            return Err(SubstructureError::InterfaceOutOfRange { dof, n });
        }
        if is_boundary[dof] {
            return Err(SubstructureError::DuplicateInterface { dof });
        }
        is_boundary[dof] = true;
        boundary.push(dof);
    }
    let internal = (0..n).filter(|&dof| !is_boundary[dof]).collect();
    Ok(Partition { boundary, internal })
}

/// Static constraint modes `Ψ = -K_ii⁻¹ K_ib`, stored row-major `ni x nb`.
fn constraint_modes(k: &[f64], n: usize, part: &Partition) -> Result<Vec<f64>, SubstructureError> {
    let ni = part.internal.len();
    let nb = part.boundary.len();
    if ni == 0 {
        return Ok(Vec::new());
    }
    let kii = gather(k, n, &part.internal, &part.internal);
    let kib = gather(k, n, &part.internal, &part.boundary);
    let (lu, piv) = lu_factor(&kii, ni).map_err(|dof| SubstructureError::SingularMatrix {
        matrix: "K_ii",
        dof,
    })?;
    let mut psi = vec![0.0; ni * nb];
    for j in 0..nb {
        let mut rhs = column(&kib, ni, nb, j);
        lu_solve(&lu, &piv, ni, &mut rhs);
        for i in 0..ni {
            psi[i * nb + j] = -rhs[i];
        }
    }
    Ok(psi)
}

/// Build the `n x nr` transformation.
///
/// Columns are the interface constraint modes first (in retained order), then
/// the fixed-interface internal modes.  `modes` is `None` for Guyan/Static
/// and `Some((phi, nm))` for Craig-Bampton, where `phi` holds `nm` vectors of
/// length `ni` (one eigenvector per entry).
fn build_transform(
    n: usize,
    part: &Partition,
    psi: &[f64],
    modes: Option<(&[Vec<f64>], usize)>,
) -> Vec<f64> {
    let nb = part.boundary.len();
    let ni = part.internal.len();
    let nm = modes.map_or(0, |(_, count)| count);
    let nr = nb + nm;
    let mut t = vec![0.0; n * nr];
    for j in 0..nb {
        for i in 0..ni {
            t[part.internal[i] * nr + j] = psi[i * nb + j];
        }
        t[part.boundary[j] * nr + j] = 1.0;
    }
    if let Some((vectors, count)) = modes {
        for (c, vector) in vectors.iter().take(count).enumerate() {
            debug_assert_eq!(vector.len(), ni);
            for i in 0..ni {
                t[part.internal[i] * nr + nb + c] = vector[i];
            }
        }
    }
    t
}

/// Condense the stiffness (and, when given, the mass) onto the interface.
///
/// This is static condensation / Guyan reduction:
///
/// ```text
/// Ψ  = -K_ii⁻¹ K_ib
/// T  = [ Ψ ; I ]                       (internal rows above interface rows)
/// K_r = Tᵀ K T = K_bb - K_bi K_ii⁻¹ K_ib
/// M_r = Tᵀ M T
/// ```
///
/// `k` is `n x n` row-major and symmetric; `m` is optional and, when given,
/// must have the same shape.  `interface` holds 0-based degrees of freedom in
/// the order they are to be retained (`*RETAINED NODAL DOFS` preserves the
/// user order, `doc/CalculiX.tex`).  `K_ii` must be invertible; a singular
/// internal block yields [`SubstructureError::SingularMatrix`].
pub fn guyan(
    k: &[f64],
    m: Option<&[f64]>,
    interface: &[usize],
) -> Result<ReducedModel, SubstructureError> {
    let n = square_dimension("K", k)?;
    validate_symmetric("K", k, n)?;
    if let Some(mass) = m {
        validate_symmetric("M", mass, n)?;
    }
    let part = partition(n, interface)?;
    let psi = constraint_modes(k, n, &part)?;
    let nb = part.boundary.len();
    let t = build_transform(n, &part, &psi, None);
    let mut reduced_k = project(k, n, &t, nb);
    symmetrize(&mut reduced_k, nb);
    let reduced_m = m.map(|mass| {
        let mut reduced = project(mass, n, &t, nb);
        symmetrize(&mut reduced, nb);
        reduced
    });
    Ok(ReducedModel {
        n_full: n,
        k: reduced_k,
        m: reduced_m,
        transform: t,
        retained: part.boundary,
        eigenvalues: None,
    })
}

/// Craig-Bampton reduction with `modes` mass-normalised internal modes.
///
/// The fixed-interface eigenproblem `K_ii Φ = M_ii Φ Λ` is solved with
/// `M_ii` positive definite (Cholesky); the lowest `modes` eigenvectors are
/// normalised to `Φᵀ M_ii Φ = I` and returned in
/// [`ReducedModel::eigenvalues`] (`Λ`).  The transformation is
///
/// ```text
/// T = [ Ψ  Φ ] ,  Ψ = -K_ii⁻¹ K_ib
///     [ 0  I ]
/// ```
///
/// and the reduced matrices are formed as `Tᵀ K T` / `Tᵀ M T`.  Requesting
/// more modes than there are internal degrees of freedom is an error
/// ([`SubstructureError::TooManyModes`]).
pub fn craig_bampton(
    k: &[f64],
    m: &[f64],
    interface: &[usize],
    modes: usize,
) -> Result<ReducedModel, SubstructureError> {
    let n = square_dimension("K", k)?;
    validate_symmetric("K", k, n)?;
    validate_symmetric("M", m, n)?;
    let part = partition(n, interface)?;
    let ni = part.internal.len();
    let nb = part.boundary.len();
    if modes > ni {
        return Err(SubstructureError::TooManyModes {
            requested: modes,
            available: ni,
        });
    }
    let psi = constraint_modes(k, n, &part)?;

    let mut eigenvalues = Vec::with_capacity(modes);
    let mut vectors: Vec<Vec<f64>> = Vec::with_capacity(modes);
    if modes > 0 {
        let kii = gather(k, n, &part.internal, &part.internal);
        let mii = gather(m, n, &part.internal, &part.internal);
        let solved = eigen::generalized_eigen(&kii, &mii, ni, modes)?;
        for mode in solved {
            eigenvalues.push(mode.eigenvalue);
            vectors.push(mode.vector);
        }
    }

    let nr = nb + modes;
    let t = build_transform(n, &part, &psi, Some((&vectors, modes)));
    let mut reduced_k = project(k, n, &t, nr);
    symmetrize(&mut reduced_k, nr);
    let mut reduced_m = project(m, n, &t, nr);
    symmetrize(&mut reduced_m, nr);

    Ok(ReducedModel {
        n_full: n,
        k: reduced_k,
        m: Some(reduced_m),
        transform: t,
        retained: part.boundary,
        eigenvalues: Some(eigenvalues),
    })
}

/// Dispatch to the reduction selected by `options`.
///
/// [`ReductionMethod::Static`] is stiffness-only static condensation: any
/// mass matrix is ignored and the result has `m == None`, matching the
/// `.mtx` stiffness file written by `*SUBSTRUCTURE GENERATE`
/// (`src/writesubmatrix.f`).
pub fn reduce(
    k: &[f64],
    m: Option<&[f64]>,
    options: &SubstructOptions,
) -> Result<ReducedModel, SubstructureError> {
    match options.method {
        ReductionMethod::Guyan => guyan(k, m, &options.interface),
        ReductionMethod::Static => guyan(k, None, &options.interface),
        ReductionMethod::CraigBampton => {
            let mass = m.ok_or(SubstructureError::MassRequired)?;
            craig_bampton(k, mass, &options.interface, options.modes)
        }
    }
}

/// Check the internal consistency of a [`ReducedModel`].
fn validate_reduced(reduced: &ReducedModel) -> Result<usize, SubstructureError> {
    let nr = reduced.n_reduced();
    if nr == 0 {
        return Err(SubstructureError::EmptySystem);
    }
    let expected = nr
        .checked_mul(nr)
        .ok_or(SubstructureError::DimensionMismatch {
            name: "K_r",
            expected: usize::MAX,
            got: reduced.k.len(),
        })?;
    if reduced.k.len() != expected {
        return Err(SubstructureError::InconsistentModel {
            what: "K_r",
            expected,
            got: reduced.k.len(),
        });
    }
    let transform = reduced
        .n_full
        .checked_mul(nr)
        .ok_or(SubstructureError::DimensionMismatch {
            name: "T",
            expected: usize::MAX,
            got: reduced.transform.len(),
        })?;
    if reduced.transform.len() != transform {
        return Err(SubstructureError::InconsistentModel {
            what: "T",
            expected: transform,
            got: reduced.transform.len(),
        });
    }
    if let Some(mass) = &reduced.m
        && mass.len() != expected
    {
        return Err(SubstructureError::InconsistentModel {
            what: "M_r",
            expected,
            got: mass.len(),
        });
    }
    if let Some(values) = &reduced.eigenvalues {
        if values.len() > nr {
            return Err(SubstructureError::InconsistentModel {
                what: "eigenvalues",
                expected: nr,
                got: values.len(),
            });
        }
        if let Some(index) = values.iter().position(|v| !v.is_finite()) {
            return Err(SubstructureError::NonFinite {
                matrix: "eigenvalues",
                index,
            });
        }
    }
    Ok(nr)
}

/// Recover the full displacement vector from reduced coordinates: `u = T q`.
///
/// `u_reduced` must have [`ReducedModel::n_reduced`] entries; it contains the
/// interface displacements followed by the internal modal coordinates (for
/// Craig-Bampton).  The operation is the exact Galerkin recovery of the
/// substructure: for a static load with no internal forces, `q` obtained
/// from `K_r q = f_r` reproduces the static solution exactly.
pub fn recover(reduced: &ReducedModel, u_reduced: &[f64]) -> Result<Vec<f64>, SubstructureError> {
    let nr = validate_reduced(reduced)?;
    if u_reduced.len() != nr {
        return Err(SubstructureError::ReducedVectorLength {
            expected: nr,
            got: u_reduced.len(),
        });
    }
    let n = reduced.n_full;
    let mut full = vec![0.0; n];
    for (i, value) in full.iter_mut().enumerate() {
        *value = dense::dot(&reduced.transform[i * nr..(i + 1) * nr], u_reduced);
    }
    Ok(full)
}

/// Maximum absolute entry of a slice, with a floor of one.
fn max_abs(a: &[f64]) -> f64 {
    a.iter().fold(1.0_f64, |m, v| m.max(v.abs()))
}

/// Check the symmetry tolerance of an `nr x nr` matrix.
fn is_symmetric(a: &[f64], nr: usize, tolerance: f64) -> bool {
    let tol = tolerance * max_abs(a);
    for i in 0..nr {
        for j in 0..i {
            if (a[i * nr + j] - a[j * nr + i]).abs() > tol {
                return false;
            }
        }
    }
    true
}

/// Verify the algebraic invariants that are encoded in a [`ReducedModel`].
///
/// From the reduced data alone the following properties can be checked:
///
/// * the reduced stiffness (and mass, if present) is symmetric;
/// * the transformation has the right shape and the interface columns carry a
///   unit entry on their retained row, while the modal columns vanish on all
///   interface rows;
/// * for Craig-Bampton, the trailing modal block satisfies `K_ΦΦ = diag(Λ)`
///   and `M_ΦΦ = I`, which is the mass orthonormality/decoupling condition.
///
/// The full-model identities `Tᵀ K T = K_r` and `Tᵀ M T = M_r` are enforced
/// by construction ([`guyan`], [`craig_bampton`]) but cannot be re-verified
/// from [`ReducedModel`] because it does not keep the original `K` and `M`;
/// a caller that has them can check those products directly.
///
/// Entries are compared with tolerance `tolerance * max(1, max |entry|)`.
/// A non-finite or non-positive tolerance returns `false`, as does an
/// inconsistent model.
pub fn check_orthogonality(reduced: &ReducedModel, tolerance: f64) -> bool {
    if !tolerance.is_finite() || tolerance <= 0.0 {
        return false;
    }
    let nr = match validate_reduced(reduced) {
        Ok(nr) => nr,
        Err(_) => return false,
    };
    if !is_symmetric(&reduced.k, nr, tolerance) {
        return false;
    }
    if let Some(mass) = &reduced.m
        && !is_symmetric(mass, nr, tolerance)
    {
        return false;
    }

    let nb = reduced.retained.len();
    let tol = tolerance * max_abs(&reduced.transform);
    for (j, &row) in reduced.retained.iter().enumerate() {
        if row >= reduced.n_full {
            return false;
        }
        if (reduced.transform[row * nr + j] - 1.0).abs() > tolerance {
            return false;
        }
    }
    // Modal columns must be zero on every interface row.
    if let Some(values) = &reduced.eigenvalues {
        for (c, _) in values.iter().enumerate() {
            for &row in &reduced.retained {
                if reduced.transform[row * nr + nb + c].abs() > tol {
                    return false;
                }
            }
        }

        // Modal block: K_ΦΦ = diag(Λ), M_ΦΦ = I.
        let offset = nr - values.len();
        let k_scale = max_abs(&reduced.k);
        let m_scale = reduced.m.as_ref().map_or(1.0, |mass| max_abs(mass));
        for i in 0..values.len() {
            for j in 0..values.len() {
                let k_value = reduced.k[(offset + i) * nr + offset + j];
                let expected_k = if i == j { values[i] } else { 0.0 };
                if (k_value - expected_k).abs() > tolerance * k_scale {
                    return false;
                }
                let Some(mass) = &reduced.m else {
                    return false;
                };
                let m_value = mass[(offset + i) * nr + offset + j];
                let expected_m = if i == j { 1.0 } else { 0.0 };
                if (m_value - expected_m).abs() > tolerance * m_scale {
                    return false;
                }
            }
        }
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn square_dimension_rejects_non_square() {
        assert_eq!(
            square_dimension("K", &[1.0, 0.0, 0.0]),
            Err(SubstructureError::NotSquare {
                matrix: "K",
                len: 3
            })
        );
        assert_eq!(
            square_dimension("K", &[]),
            Err(SubstructureError::EmptySystem)
        );
        assert_eq!(square_dimension("K", &[1.0, 0.0, 0.0, 1.0]), Ok(2));
    }

    #[test]
    fn partition_preserves_user_order() {
        let part = partition(5, &[4, 1]).expect("valid partition");
        assert_eq!(part.boundary, vec![4, 1]);
        assert_eq!(part.internal, vec![0, 2, 3]);
    }
}
