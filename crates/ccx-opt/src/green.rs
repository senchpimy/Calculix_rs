//! Green-function and adjoint utilities.
//!
//! Original sources followed
//! -------------------------
//!
//! * `src/greens.f` — reading `*GREEN`: the procedure (`nmethod=13`) is a
//!   linear perturbation calculation; all nonzero boundary conditions are
//!   removed and `PERTURBATION` enables the modified tangent from a previous
//!   nonlinear step.
//! * `src/cloads.f` (`OMEGA0=`) — the scalar frequency is squared before it
//!   is stored as the shift of the dynamic stiffness matrix.
//! * `src/arpack.c` (`igreen == 1`) — for every `*CLOAD` entry one unit force
//!   is applied at the corresponding active degree of freedom and the system
//!
//!   ```text
//!   (K - omega0^2 M) X_j = E_j
//!   ```
//!
//!   is solved.  The force value on `*CLOAD` is immaterial (it is overwritten
//!   by `omega0^2` in `cloads.f`).  The columns `X_j` are the Green functions
//!   stored in the `.eig` file.
//! * `src/objectivemain_se.c` (`GREEN` design response) — the derivative of a
//!   Green function with respect to a design variable `s` is obtained from
//!   the same factored dynamic stiffness:
//!
//!   ```text
//!   (K - omega0^2 M) dX_j/ds = -(dK/ds - omega0^2 dM/ds) X_j.
//!   ```
//!
//! * `doc/CalculiX.tex`, subsection "Green functions" — definition of the
//!   unit-force Green functions and of the `GREEN` design response.
//!
//! Conventions
//! -----------
//!
//! * [`GreenFunctions`] stores one column per unit source.  The source is a
//!   degree of freedom index (0-based), mirroring the active-dof map of the
//!   solver.
//! * [`Receiver`] is a linear functional of the displacement vector, e.g. a
//!   nodal displacement component (`dofs=[j], weights=[1]`) or a shape
//!   function interpolation at a point receiver.
//! * The analytic free-space kernels [`free_space_green`] are the fundamental
//!   solutions of `-ΔG = δ`:
//!   `G_1 = -|x|/2`, `G_2 = -ln(r)/(2π)`, `G_3 = 1/(4π r)`.  They are the
//!   continuum limit `omega0 -> 0` of the discrete operator above (the
//!   positive stiffness operator is `-Δ`).
//!
//! Hook for the solver
//! -------------------
//!
//! `ccx-solver` owns the sparse assembly/factorisation.  It only needs to
//! implement [`GreenSolver`] for its factored `K - omega0^2 M` operator, then:
//!
//! 1. call [`green_functions_from_solver`] with the active dofs of every
//!    `*CLOAD` line to obtain the Green columns (`green1`/`green3`/`green4`
//!    store them in the `.eig` file; `*NODE FILE` prints them);
//! 2. call [`green_receiver_derivative`] with an `operator_derivative`
//!    closure that applies `dK/ds - omega0^2 dM/ds` to a vector (the solver
//!    already builds `df`/`dxstiff` in `mafillsmmain_se`), or
//!    [`green_function_derivative`] to obtain all derivative columns;
//! 3. for a `GREEN` design response of a `TYPE=ORIENTATION` sensitivity step
//!    use the orientation utilities of [`crate::orientation`] to perturb the
//!    material axes and feed the resulting `dK/ds` into the closure.

use crate::error::OptError;

/// Linear solver abstraction used by the Green/adjoint kernels.
///
/// The solver represents the already assembled dynamic stiffness
/// `A = K - omega0^2 M` (or any other linearised operator) and must solve
/// `A x = rhs`.  Symmetric operators only need [`Self::solve`].
pub trait GreenSolver {
    /// Number of degrees of freedom.
    fn dimension(&self) -> usize;
    /// Solves `A x = rhs`.
    fn solve(&mut self, rhs: &[f64]) -> Result<Vec<f64>, OptError>;
    /// Solves `A^T x = rhs`.  Defaults to [`Self::solve`] for symmetric `A`.
    fn solve_transpose(&mut self, rhs: &[f64]) -> Result<Vec<f64>, OptError> {
        self.solve(rhs)
    }
}

/// Dense LU-factored linear operator implementing [`GreenSolver`].
///
/// This is the reference/CPU implementation used by tests and small models;
/// large finite-element systems should provide their own [`GreenSolver`]
/// wrapper around the sparse factorisation.
#[derive(Debug, Clone)]
pub struct DenseLinearSolver {
    lu: Vec<Vec<f64>>,
    pivots: Vec<usize>,
}

impl DenseLinearSolver {
    /// Factors a square dense matrix with partial pivoting.
    pub fn new(matrix: Vec<Vec<f64>>) -> Result<Self, OptError> {
        let n = matrix.len();
        if n == 0 {
            return Err(OptError::Empty("linear system"));
        }
        if matrix.iter().any(|row| row.len() != n) {
            return Err(OptError::DimensionMismatch {
                context: "linear system matrix",
                expected: n,
                got: matrix.iter().find(|row| row.len() != n).map_or(n, Vec::len),
            });
        }
        if matrix.iter().flatten().any(|value| !value.is_finite()) {
            return Err(OptError::NonFinite("linear system matrix"));
        }
        let mut lu = matrix;
        let mut pivots: Vec<usize> = (0..n).collect();
        let eps = 1e-14;
        for column in 0..n {
            let pivot = (column..n)
                .max_by(|&left, &right| lu[left][column].abs().total_cmp(&lu[right][column].abs()))
                .unwrap_or(column);
            let scale = lu[pivot][column].abs();
            if scale <= eps {
                return Err(OptError::Message(
                    "singular Green operator: zero pivot".into(),
                ));
            }
            if pivot != column {
                lu.swap(column, pivot);
                pivots.swap(column, pivot);
            }
            let diagonal = lu[column][column];
            for row in (column + 1)..n {
                let factor = lu[row][column] / diagonal;
                lu[row][column] = factor;
                for index in (column + 1)..n {
                    lu[row][index] -= factor * lu[column][index];
                }
            }
        }
        Ok(Self { lu, pivots })
    }

    /// Builds and factors `K - omega0^2 M`.
    ///
    /// `mass` may be `None` for a purely static operator.  `omega0` is the
    /// angular frequency as written on `*CLOAD, OMEGA0=`; it is squared in
    /// the dynamic stiffness exactly like `cloads.f`.
    pub fn dynamic(
        stiffness: &[Vec<f64>],
        mass: Option<&[Vec<f64>]>,
        omega0: f64,
    ) -> Result<Self, OptError> {
        let n = stiffness.len();
        if n == 0 {
            return Err(OptError::Empty("stiffness matrix"));
        }
        if stiffness.iter().any(|row| row.len() != n) {
            return Err(OptError::DimensionMismatch {
                context: "stiffness matrix",
                expected: n,
                got: stiffness
                    .iter()
                    .find(|row| row.len() != n)
                    .map_or(n, Vec::len),
            });
        }
        if stiffness.iter().flatten().any(|value| !value.is_finite()) {
            return Err(OptError::NonFinite("stiffness matrix"));
        }
        if !omega0.is_finite() {
            return Err(OptError::NonFinite("omega0"));
        }
        let omega0_squared = omega0 * omega0;
        let mut matrix = stiffness.to_vec();
        if let Some(mass) = mass {
            if mass.len() != n || mass.iter().any(|row| row.len() != n) {
                return Err(OptError::DimensionMismatch {
                    context: "mass matrix",
                    expected: n,
                    got: mass.len(),
                });
            }
            if mass.iter().flatten().any(|value| !value.is_finite()) {
                return Err(OptError::NonFinite("mass matrix"));
            }
            for (row, mass_row) in matrix.iter_mut().zip(mass.iter()) {
                for (entry, mass_entry) in row.iter_mut().zip(mass_row.iter()) {
                    *entry -= omega0_squared * mass_entry;
                }
            }
        }
        Self::new(matrix)
    }

    fn solve_inner(&self, rhs: &[f64], transpose: bool) -> Result<Vec<f64>, OptError> {
        let n = self.lu.len();
        if rhs.len() != n {
            return Err(OptError::DimensionMismatch {
                context: "linear system right-hand side",
                expected: n,
                got: rhs.len(),
            });
        }
        if rhs.iter().any(|value| !value.is_finite()) {
            return Err(OptError::NonFinite("linear system right-hand side"));
        }
        if transpose {
            // A^T = U^T L^T P with P A = L U.
            let mut y = vec![0.0; n];
            for i in 0..n {
                let mut sum = rhs[i];
                for j in 0..i {
                    sum -= self.lu[j][i] * y[j];
                }
                y[i] = sum / self.lu[i][i];
            }
            let mut z = vec![0.0; n];
            for i in (0..n).rev() {
                let mut sum = y[i];
                for j in (i + 1)..n {
                    sum -= self.lu[j][i] * z[j];
                }
                z[i] = sum;
            }
            let mut x = vec![0.0; n];
            for (current, &original) in self.pivots.iter().enumerate() {
                x[original] = z[current];
            }
            Ok(x)
        } else {
            let mut y: Vec<f64> = self.pivots.iter().map(|&row| rhs[row]).collect();
            for i in 0..n {
                for j in 0..i {
                    let factor = self.lu[i][j];
                    if factor != 0.0 {
                        y[i] -= factor * y[j];
                    }
                }
            }
            for i in (0..n).rev() {
                for j in (i + 1)..n {
                    let factor = self.lu[i][j];
                    if factor != 0.0 {
                        y[i] -= factor * y[j];
                    }
                }
                y[i] /= self.lu[i][i];
            }
            Ok(y)
        }
    }
}

impl GreenSolver for DenseLinearSolver {
    fn dimension(&self) -> usize {
        self.lu.len()
    }

    fn solve(&mut self, rhs: &[f64]) -> Result<Vec<f64>, OptError> {
        self.solve_inner(rhs, false)
    }

    fn solve_transpose(&mut self, rhs: &[f64]) -> Result<Vec<f64>, OptError> {
        self.solve_inner(rhs, true)
    }
}

/// One column per unit-force source.
///
/// `columns[j][dof]` is the displacement of degree of freedom `dof` under a
/// unit force at `sources[j]`, i.e. the Green function `X_j` of `greens.f`
/// and `arpack.c`.
#[derive(Debug, Clone, PartialEq)]
pub struct GreenFunctions {
    /// Number of degrees of freedom.
    pub dimension: usize,
    /// Scalar angular frequency `omega0` as written on `*CLOAD, OMEGA0=`.
    pub omega0: f64,
    /// Active degree of freedom index of each unit-force source.
    pub sources: Vec<usize>,
    /// Green columns; `columns[j]` has length `dimension`.
    pub columns: Vec<Vec<f64>>,
}

impl GreenFunctions {
    /// Number of Green functions (unit-force sources).
    pub fn source_count(&self) -> usize {
        self.columns.len()
    }

    /// Returns one Green column.
    pub fn column(&self, source_index: usize) -> Result<&[f64], OptError> {
        self.columns
            .get(source_index)
            .map(Vec::as_slice)
            .ok_or(OptError::DimensionMismatch {
                context: "Green source index",
                expected: self.columns.len(),
                got: source_index + 1,
            })
    }

    /// Evaluates one entry `X_j[dof]`.
    pub fn value(&self, source_index: usize, dof: usize) -> Result<f64, OptError> {
        let column = self.column(source_index)?;
        column.get(dof).copied().ok_or(OptError::DimensionMismatch {
            context: "Green receiver dof",
            expected: self.dimension,
            got: dof + 1,
        })
    }

    /// Evaluates a receiver functional `w^T X_j` for every source.
    pub fn response_at(&self, receiver: &Receiver) -> Result<Vec<f64>, OptError> {
        self.columns
            .iter()
            .map(|column| receiver.evaluate(column))
            .collect()
    }

    /// Evaluates several receivers; result is indexed `[receiver][source]`.
    pub fn response_matrix(&self, receivers: &[Receiver]) -> Result<Vec<Vec<f64>>, OptError> {
        receivers
            .iter()
            .map(|receiver| self.response_at(receiver))
            .collect()
    }
}

/// Linear receiver functional of a displacement field (response point).
///
/// For a single nodal degree of freedom use [`Receiver::nodal`].  For a point
/// inside an element the integration layer supplies the element dofs and the
/// shape-function values as `weights` (partition of unity).
#[derive(Debug, Clone, PartialEq)]
pub struct Receiver {
    /// 0-based degree-of-freedom indices.
    pub dofs: Vec<usize>,
    /// Linear weights, same length as `dofs`.
    pub weights: Vec<f64>,
}

impl Receiver {
    /// Creates a receiver, validating dimensions and finiteness.
    pub fn new(dofs: Vec<usize>, weights: Vec<f64>) -> Result<Self, OptError> {
        if dofs.is_empty() {
            return Err(OptError::Empty("receiver"));
        }
        if dofs.len() != weights.len() {
            return Err(OptError::DimensionMismatch {
                context: "receiver weights",
                expected: dofs.len(),
                got: weights.len(),
            });
        }
        if weights.iter().any(|value| !value.is_finite()) {
            return Err(OptError::NonFinite("receiver weight"));
        }
        Ok(Self { dofs, weights })
    }

    /// A single nodal displacement component with unit weight.
    pub fn nodal(dof: usize) -> Self {
        Self {
            dofs: vec![dof],
            weights: vec![1.0],
        }
    }

    /// Evaluates `w^T u`.
    pub fn evaluate(&self, field: &[f64]) -> Result<f64, OptError> {
        let mut sum = 0.0;
        for (&dof, &weight) in self.dofs.iter().zip(self.weights.iter()) {
            let value = *field.get(dof).ok_or(OptError::DimensionMismatch {
                context: "receiver dof",
                expected: field.len(),
                got: dof + 1,
            })?;
            sum += weight * value;
        }
        if !sum.is_finite() {
            return Err(OptError::NonFinite("receiver response"));
        }
        Ok(sum)
    }

    fn weights_vector(&self, dimension: usize) -> Result<Vec<f64>, OptError> {
        let mut vector = vec![0.0; dimension];
        for (&dof, &weight) in self.dofs.iter().zip(self.weights.iter()) {
            let slot = vector.get_mut(dof).ok_or(OptError::DimensionMismatch {
                context: "receiver dof",
                expected: dimension,
                got: dof + 1,
            })?;
            *slot += weight;
        }
        Ok(vector)
    }
}

/// Solves `A X_j = E_j` for the given unit-force source dofs.
///
/// `omega0` is stored verbatim in the result; the solver passed here must
/// already represent `A = K - omega0^2 M`.  For a dense reference system use
/// [`DenseLinearSolver::dynamic`] and this function, or the convenience
/// [`dense_green_functions`].
pub fn green_functions_from_solver<S: GreenSolver>(
    solver: &mut S,
    omega0: f64,
    sources: &[usize],
) -> Result<GreenFunctions, OptError> {
    if !omega0.is_finite() {
        return Err(OptError::NonFinite("omega0"));
    }
    if sources.is_empty() {
        return Err(OptError::Empty("Green sources"));
    }
    let dimension = solver.dimension();
    if dimension == 0 {
        return Err(OptError::Empty("Green system"));
    }
    let mut columns = Vec::with_capacity(sources.len());
    for &source in sources {
        if source >= dimension {
            return Err(OptError::DimensionMismatch {
                context: "Green source dof",
                expected: dimension,
                got: source + 1,
            });
        }
        let mut rhs = vec![0.0; dimension];
        rhs[source] = 1.0;
        let column = solver.solve(&rhs)?;
        if column.len() != dimension {
            return Err(OptError::DimensionMismatch {
                context: "Green solution vector",
                expected: dimension,
                got: column.len(),
            });
        }
        if column.iter().any(|value| !value.is_finite()) {
            return Err(OptError::NonFinite("Green solution"));
        }
        columns.push(column);
    }
    Ok(GreenFunctions {
        dimension,
        omega0,
        sources: sources.to_vec(),
        columns,
    })
}

/// Dense convenience wrapper around `(K - omega0^2 M) X_j = E_j`.
///
/// `mass = None` gives the static Green functions (`omega0` only stored).
pub fn dense_green_functions(
    stiffness: &[Vec<f64>],
    mass: Option<&[Vec<f64>]>,
    omega0: f64,
    sources: &[usize],
) -> Result<GreenFunctions, OptError> {
    let mut solver = DenseLinearSolver::dynamic(stiffness, mass, omega0)?;
    green_functions_from_solver(&mut solver, omega0, sources)
}

/// Solves the adjoint system `A^T λ = g` for a receiver functional `g = w`.
pub fn adjoint_solve<S: GreenSolver>(
    solver: &mut S,
    receiver: &Receiver,
) -> Result<Vec<f64>, OptError> {
    let dimension = solver.dimension();
    if dimension == 0 {
        return Err(OptError::Empty("adjoint system"));
    }
    let rhs = receiver.weights_vector(dimension)?;
    let solution = solver.solve_transpose(&rhs)?;
    if solution.len() != dimension {
        return Err(OptError::DimensionMismatch {
            context: "adjoint solution",
            expected: dimension,
            got: solution.len(),
        });
    }
    if solution.iter().any(|value| !value.is_finite()) {
        return Err(OptError::NonFinite("adjoint solution"));
    }
    Ok(solution)
}

/// Applies one derivative column `dX_j/ds = -A^{-1} (dA/ds X_j)`.
///
/// `operator_derivative` applies the matrix `dA/ds` (for a Green step
/// `dK/ds - omega0^2 dM/ds`) to a vector.  The result has the same metadata
/// as `green` and its columns are the derivatives of the Green functions.
pub fn green_function_derivative<S: GreenSolver, F>(
    solver: &mut S,
    green: &GreenFunctions,
    operator_derivative: &F,
) -> Result<GreenFunctions, OptError>
where
    F: Fn(&[f64]) -> Result<Vec<f64>, OptError>,
{
    let dimension = solver.dimension();
    if dimension != green.dimension {
        return Err(OptError::DimensionMismatch {
            context: "Green derivative system",
            expected: green.dimension,
            got: dimension,
        });
    }
    if green.columns.len() != green.sources.len() {
        return Err(OptError::DimensionMismatch {
            context: "Green columns and sources",
            expected: green.sources.len(),
            got: green.columns.len(),
        });
    }
    let mut columns = Vec::with_capacity(green.columns.len());
    for column in &green.columns {
        if column.len() != dimension {
            return Err(OptError::DimensionMismatch {
                context: "Green column",
                expected: dimension,
                got: column.len(),
            });
        }
        let derivative = operator_derivative(column)?;
        if derivative.len() != dimension {
            return Err(OptError::DimensionMismatch {
                context: "operator derivative result",
                expected: dimension,
                got: derivative.len(),
            });
        }
        if derivative.iter().any(|value| !value.is_finite()) {
            return Err(OptError::NonFinite("operator derivative"));
        }
        let rhs: Vec<f64> = derivative.into_iter().map(|value| -value).collect();
        let solved = solver.solve(&rhs)?;
        if solved.len() != dimension || solved.iter().any(|value| !value.is_finite()) {
            return Err(OptError::NonFinite("Green sensitivity"));
        }
        columns.push(solved);
    }
    Ok(GreenFunctions {
        dimension,
        omega0: green.omega0,
        sources: green.sources.clone(),
        columns,
    })
}

/// Adjoint derivative of a receiver response `g^T X_j`:
/// `d(g^T X_j)/ds = -λ^T (dA/ds X_j)` with `A^T λ = g`.
///
/// Returns one value per Green source.  This is the adjoint counterpart of
/// [`green_function_derivative`] and avoids solving one system per receiver.
pub fn green_receiver_derivative<S: GreenSolver, F>(
    solver: &mut S,
    green: &GreenFunctions,
    receiver: &Receiver,
    operator_derivative: &F,
) -> Result<Vec<f64>, OptError>
where
    F: Fn(&[f64]) -> Result<Vec<f64>, OptError>,
{
    if solver.dimension() != green.dimension {
        return Err(OptError::DimensionMismatch {
            context: "Green adjoint system",
            expected: green.dimension,
            got: solver.dimension(),
        });
    }
    let adjoint = adjoint_solve(solver, receiver)?;
    let mut result = Vec::with_capacity(green.columns.len());
    for column in &green.columns {
        if column.len() != green.dimension {
            return Err(OptError::DimensionMismatch {
                context: "Green column",
                expected: green.dimension,
                got: column.len(),
            });
        }
        let derivative = operator_derivative(column)?;
        if derivative.len() != green.dimension {
            return Err(OptError::DimensionMismatch {
                context: "operator derivative result",
                expected: green.dimension,
                got: derivative.len(),
            });
        }
        if derivative.iter().any(|value| !value.is_finite()) {
            return Err(OptError::NonFinite("operator derivative"));
        }
        let value = -adjoint
            .iter()
            .zip(derivative.iter())
            .map(|(left, right)| left * right)
            .sum::<f64>();
        if !value.is_finite() {
            return Err(OptError::NonFinite("Green receiver sensitivity"));
        }
        result.push(value);
    }
    Ok(result)
}

/// Spatial dimension of the analytic continuation medium.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum MediumDimension {
    One,
    Two,
    Three,
}

impl MediumDimension {
    /// Number of spatial coordinates used by the kernel.
    pub fn coordinates(self) -> usize {
        match self {
            Self::One => 1,
            Self::Two => 2,
            Self::Three => 3,
        }
    }
}

/// Static free-space Green function of `-ΔG = δ` in 1D, 2D or 3D.
///
/// * 1D: `G = -|x - ξ| / 2` (the jump is `-[dG/dx] = 1`);
/// * 2D: `G = -ln(r) / (2π)`;
/// * 3D: `G = 1 / (4π r)`.
///
/// For 1D and 2D only the leading coordinates of the 3-vectors are used.
/// The source and receiver must be distinct; a coincident pair returns an
/// error instead of `±inf`/`NaN`.
pub fn free_space_green(
    dimension: MediumDimension,
    source: [f64; 3],
    receiver: [f64; 3],
) -> Result<f64, OptError> {
    if source
        .iter()
        .chain(receiver.iter())
        .any(|value| !value.is_finite())
    {
        return Err(OptError::NonFinite("Green point coordinate"));
    }
    let count = dimension.coordinates();
    let mut squared = 0.0;
    for axis in 0..count {
        let delta = receiver[axis] - source[axis];
        squared += delta * delta;
    }
    if squared <= 0.0 {
        return Err(OptError::Message(
            "Green function is singular at the source point".into(),
        ));
    }
    let radius = squared.sqrt();
    let value = match dimension {
        MediumDimension::One => -0.5 * radius,
        MediumDimension::Two => -radius.ln() / (2.0 * std::f64::consts::PI),
        MediumDimension::Three => 1.0 / (4.0 * std::f64::consts::PI * radius),
    };
    if !value.is_finite() {
        return Err(OptError::NonFinite("free-space Green function"));
    }
    Ok(value)
}

/// Evaluates [`free_space_green`] for every `(receiver, source)` pair.
///
/// The result is indexed `[receiver][source]`, matching
/// [`GreenFunctions::response_matrix`].
pub fn free_space_green_response(
    dimension: MediumDimension,
    sources: &[[f64; 3]],
    receivers: &[[f64; 3]],
) -> Result<Vec<Vec<f64>>, OptError> {
    if sources.is_empty() {
        return Err(OptError::Empty("Green sources"));
    }
    if receivers.is_empty() {
        return Err(OptError::Empty("Green receivers"));
    }
    let mut matrix = Vec::with_capacity(receivers.len());
    for &receiver in receivers {
        let mut row = Vec::with_capacity(sources.len());
        for &source in sources {
            row.push(free_space_green(dimension, source, receiver)?);
        }
        matrix.push(row);
    }
    Ok(matrix)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn assert_close(actual: f64, expected: f64, tolerance: f64) {
        assert!(
            (actual - expected).abs() <= tolerance,
            "{actual} vs {expected} (diff {})",
            (actual - expected).abs()
        );
    }

    #[test]
    fn dense_green_functions_match_the_explicit_inverse() {
        // A = [[4, 1, 0], [1, 3, 1], [0, 1, 2]]; verify against direct solves.
        let k = [
            vec![4.0, 1.0, 0.0],
            vec![1.0, 3.0, 1.0],
            vec![0.0, 1.0, 2.0],
        ];
        let green = dense_green_functions(&k, None, 0.0, &[0, 2]).unwrap();
        assert_eq!(green.dimension, 3);
        assert_eq!(green.source_count(), 2);
        // K * X_0 = e_0 and K * X_2 = e_2.
        for (column, source) in green.columns.iter().zip([0usize, 2usize]) {
            for (row, k_row) in k.iter().enumerate() {
                let product: f64 = k_row.iter().zip(column.iter()).map(|(a, b)| a * b).sum();
                assert_close(product, if row == source { 1.0 } else { 0.0 }, 1e-13);
            }
        }
        assert_close(green.value(0, 1).unwrap(), -0.111_111_111_111_111_12, 1e-13);
    }

    #[test]
    fn dynamic_stiffness_uses_omega0_squared() {
        // Two uncoupled oscillators: (2 - w^2) x = 1 and (8 - 2 w^2) y = 1.
        let k = [vec![2.0, 0.0], vec![0.0, 8.0]];
        let m = [vec![1.0, 0.0], vec![0.0, 2.0]];
        let omega0 = 0.5;
        let green = dense_green_functions(&k, Some(&m), omega0, &[0]).unwrap();
        assert_close(
            green.value(0, 0).unwrap(),
            1.0 / (2.0 - omega0 * omega0),
            1e-14,
        );
        let green = dense_green_functions(&k, Some(&m), omega0, &[1]).unwrap();
        assert_close(
            green.value(0, 1).unwrap(),
            1.0 / (8.0 - 2.0 * omega0 * omega0),
            1e-14,
        );
    }

    #[test]
    fn receiver_response_and_adjoint_derivative_match_finite_difference() {
        // A(p) = K + p M, scalar p = 0.4; source 0, receiver 2.
        let k = [
            vec![4.0, 1.0, 0.0],
            vec![1.0, 3.0, 1.0],
            vec![0.0, 1.0, 2.0],
        ];
        let m = [
            vec![1.0, 0.0, 0.0],
            vec![0.0, 2.0, 0.0],
            vec![0.0, 0.0, 3.0],
        ];
        let p = 0.4_f64;
        let dynamic = |p: f64| {
            k.iter()
                .zip(m.iter())
                .map(|(kr, mr)| {
                    kr.iter()
                        .zip(mr.iter())
                        .map(|(kv, mv)| kv + p * mv)
                        .collect()
                })
                .collect::<Vec<Vec<f64>>>()
        };
        let mut solver = DenseLinearSolver::new(dynamic(p)).unwrap();
        let green = green_functions_from_solver(&mut solver, 0.0, &[0]).unwrap();
        let receiver = Receiver::new(vec![1, 2], vec![0.25, 1.0]).unwrap();
        let response = green.response_at(&receiver).unwrap()[0];
        let derivative = green_receiver_derivative(&mut solver, &green, &receiver, &|vector| {
            let mut product = vec![0.0; vector.len()];
            for (row, value) in product.iter_mut().enumerate() {
                *value = (0..vector.len()).map(|j| m[row][j] * vector[j]).sum();
            }
            Ok(product)
        })
        .unwrap()[0];

        // Central difference of the receiver response.
        let step = 1e-6;
        let mut plus_solver = DenseLinearSolver::new(dynamic(p + step)).unwrap();
        let plus = green_functions_from_solver(&mut plus_solver, 0.0, &[0])
            .unwrap()
            .response_at(&receiver)
            .unwrap()[0];
        let mut minus_solver = DenseLinearSolver::new(dynamic(p - step)).unwrap();
        let minus = green_functions_from_solver(&mut minus_solver, 0.0, &[0])
            .unwrap()
            .response_at(&receiver)
            .unwrap()[0];
        let numeric = (plus - minus) / (2.0 * step);
        assert_close(derivative, numeric, 1e-8);
        let _ = response;

        // Direct derivative columns obey d(g^T X)/dp too.
        let derivative_green = green_function_derivative(&mut solver, &green, &|vector| {
            let mut product = vec![0.0; vector.len()];
            for (row, value) in product.iter_mut().enumerate() {
                *value = (0..vector.len()).map(|j| m[row][j] * vector[j]).sum();
            }
            Ok(product)
        })
        .unwrap();
        assert_close(
            derivative_green.response_at(&receiver).unwrap()[0],
            derivative,
            1e-12,
        );
    }

    #[test]
    fn dense_transpose_solve_handles_nonsymmetric_systems() {
        let matrix = vec![
            vec![2.0, 3.0, 1.0],
            vec![1.0, -1.0, 2.0],
            vec![4.0, 2.0, 0.5],
        ];
        let mut solver = DenseLinearSolver::new(matrix.clone()).unwrap();
        let rhs = vec![1.0, -2.0, 0.5];
        let x = solver.solve(&rhs).unwrap();
        for (row, &b) in rhs.iter().enumerate() {
            let product: f64 = (0..3).map(|j| matrix[row][j] * x[j]).sum();
            assert_close(product, b, 1e-12);
        }
        let xt = solver.solve_transpose(&rhs).unwrap();
        for (row, &b) in rhs.iter().enumerate() {
            let product: f64 = (0..3).map(|j| matrix[j][row] * xt[j]).sum();
            assert_close(product, b, 1e-12);
        }
    }

    #[test]
    fn free_space_green_1d_2d_3d_match_known_fundamental_solutions() {
        // 1D: G = -|x|/2, jump [G'] = -1.
        let g1 = free_space_green(MediumDimension::One, [0.0; 3], [2.5, 0.0, 0.0]).unwrap();
        assert_close(g1, -1.25, 1e-15);
        // 2D: G = -ln(r)/(2pi), flux around a circle is 1.
        let g2 = free_space_green(MediumDimension::Two, [0.0; 3], [3.0, 4.0, 0.0]).unwrap();
        assert_close(g2, -5.0_f64.ln() / (2.0 * std::f64::consts::PI), 1e-15);
        // 3D: G = 1/(4pi r).
        let g3 =
            free_space_green(MediumDimension::Three, [1.0, 2.0, 3.0], [1.0, 2.0, 8.0]).unwrap();
        assert_close(g3, 1.0 / (4.0 * std::f64::consts::PI * 5.0), 1e-15);

        // Numerical flux of the 2D kernel across the unit circle:
        // ∫ ∂G/∂r ds = -1 for -ΔG = δ.
        let mut flux = 0.0;
        let n = 4096;
        for k in 0..n {
            let theta = 2.0 * std::f64::consts::PI * k as f64 / n as f64;
            let dr = 1e-6;
            let r = 1.0;
            let gp = free_space_green(
                MediumDimension::Two,
                [0.0; 3],
                [(r + dr) * theta.cos(), (r + dr) * theta.sin(), 0.0],
            )
            .unwrap();
            let gm = free_space_green(
                MediumDimension::Two,
                [0.0; 3],
                [(r - dr) * theta.cos(), (r - dr) * theta.sin(), 0.0],
            )
            .unwrap();
            let dg_dr = (gp - gm) / (2.0 * dr);
            flux += dg_dr * 2.0 * std::f64::consts::PI / n as f64;
        }
        assert_close(flux, -1.0, 1e-6);

        // 3D flux on a sphere of radius 1 using Gauss-Legendre in cos(theta).
        let gauss_x: [f64; 8] = [
            -0.960_289_856_497_536_3,
            -0.796_666_477_413_626_7,
            -0.525_532_409_916_329_1,
            -0.183_434_642_495_649_8,
            0.183_434_642_495_649_8,
            0.525_532_409_916_329_1,
            0.796_666_477_413_626_7,
            0.960_289_856_497_536_3,
        ];
        let positive_w = [
            0.101_228_536_290_375_83,
            0.222_381_034_453_374_93,
            0.313_706_645_877_887_3,
            0.362_683_783_378_362,
        ];
        let gauss_w = [
            positive_w[0],
            positive_w[1],
            positive_w[2],
            positive_w[3],
            positive_w[3],
            positive_w[2],
            positive_w[1],
            positive_w[0],
        ];
        let mut flux3 = 0.0;
        let dr = 1e-6;
        for (&mu, &w) in gauss_x.iter().zip(gauss_w.iter()) {
            let sin_theta = (1.0 - mu * mu).sqrt();
            for k in 0..64 {
                let phi = 2.0 * std::f64::consts::PI * k as f64 / 64.0;
                let dir = [sin_theta * phi.cos(), sin_theta * phi.sin(), mu];
                let gp = free_space_green(
                    MediumDimension::Three,
                    [0.0; 3],
                    [
                        dir[0] * (1.0 + dr),
                        dir[1] * (1.0 + dr),
                        dir[2] * (1.0 + dr),
                    ],
                )
                .unwrap();
                let gm = free_space_green(
                    MediumDimension::Three,
                    [0.0; 3],
                    [
                        dir[0] * (1.0 - dr),
                        dir[1] * (1.0 - dr),
                        dir[2] * (1.0 - dr),
                    ],
                )
                .unwrap();
                let dg_dr = (gp - gm) / (2.0 * dr);
                flux3 += dg_dr * w * (2.0 * std::f64::consts::PI / 64.0);
            }
        }
        assert_close(flux3, -1.0, 1e-6);
    }

    #[test]
    fn response_matrix_and_validation_errors() {
        let sources = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
        let receivers = [[0.5, 0.0, 0.0], [2.0, 0.0, 0.0]];
        let matrix = free_space_green_response(MediumDimension::One, &sources, &receivers).unwrap();
        assert_eq!(matrix.len(), 2);
        assert_eq!(matrix[0].len(), 2);
        let _ = receivers;
        assert_close(matrix[0][0], -0.25, 1e-15);
        assert_close(matrix[0][1], -0.25, 1e-15);
        assert!(free_space_green(MediumDimension::Three, [1.0; 3], [1.0; 3]).is_err());
        assert!(Receiver::new(vec![], vec![]).is_err());
        assert!(Receiver::new(vec![0, 1], vec![1.0]).is_err());
        let k = vec![vec![1.0, 2.0], vec![2.0, 4.0]];
        assert!(dense_green_functions(&k, None, 0.0, &[0]).is_err());
        assert!(DenseLinearSolver::new(vec![]).is_err());
    }
}
