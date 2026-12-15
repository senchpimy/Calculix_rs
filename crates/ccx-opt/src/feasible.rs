//! Feasible-direction optimisation (gradient projection).
//!
//! Original sources followed
//! -------------------------
//!
//! * `src/feasibledirection.c` — driver of a `*FEASIBLE DIRECTION` step:
//!   `checkconstraint` (active set from the function values), `scalesen`
//!   (unit-length sensitivities, sign change for minimisation),
//!   `gradientprojection.c`/`nmatrix.f`/`preprojectgrad.f`/`projectgrad.f`
//!   (projection on the complement of the active-constraint normals),
//!   `checkprojectgrad.f` (Lagrange multiplier sign test), then
//!   `calcfeasibledirection_gp.f` (final projected gradient).
//! * `src/calcfeasibledirection_gd.f` — the alternative gradient-descent
//!   direction (kept as [`gradient_descent_direction`] for completeness).
//! * `src/writeinputdeck2.f` — the design-variable update
//!   `x += tinc * feasdir` after `scalesen(iscaleflag=4)`.
//! * `doc/CalculiX.tex`, subsection "Feasible Direction" — the projection
//!   `c = (I - N (NᵀN)⁻¹ Nᵀ) b` and the active-set sign rules.
//!
//! Conventions reproduced
//! ----------------------
//!
//! * A constraint is an inequality.  For an `LE` constraint the source
//!   normalises the function value as `g/bound - 1`; for `GE` it uses
//!   `1 - g/bound` (see `checkconstraint.f`).  A constraint is active when
//!   this normalised value is non-negative.
//! * Every sensitivity vector is first scaled to unit Euclidean length
//!   (`scalesen.f`, `iscaleflag=1`).  The projection therefore works on
//!   normalised normals.
//! * The Lagrange multiplier of an active `LE` constraint must be negative
//!   and that of an active `GE` constraint positive; otherwise the
//!   constraint is removed from the active set and the system is solved
//!   again (`checkprojectgrad.f`).
//! * The final direction is the complement of the projection, scaled so that
//!   its largest absolute component is one (`calcfeasibledirection_gp.f` and
//!   `scalesen.f`, `iscaleflag=4`).  The mesh-modification size `tinc`
//!   (`*FEASIBLE DIRECTION` second line) multiplies this unit direction.
//!
//! [`optimize_feasible_direction`] wraps one feasible-direction step in an
//! outer loop with move limits, a backtracking line search and an explicit
//! design-variable update; that outer loop is the part the CalculiX scripts
//! perform externally by re-meshing and re-solving the FE model.

use crate::error::OptError;

/// Sense of an inequality constraint as written on `*CONSTRAINT`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum ConstraintSense {
    /// `LE`: the admissible side is `value <= bound`.
    LessEqual,
    /// `GE`: the admissible side is `value >= bound`.
    GreaterEqual,
}

/// Normalised constraint value used by `checkconstraint.f`.
///
/// `LE` gives `value/bound - 1`, `GE` gives `1 - value/bound`.  Negative
/// values are feasible, zero is the constraint boundary and positive values
/// are violations.
pub fn normalized_constraint_value(
    value: f64,
    bound: f64,
    sense: ConstraintSense,
) -> Result<f64, OptError> {
    if !value.is_finite() {
        return Err(OptError::NonFinite("constraint function value"));
    }
    if !bound.is_finite() || bound == 0.0 {
        return Err(OptError::Message(
            "constraint bound must be finite and non-zero".into(),
        ));
    }
    Ok(match sense {
        ConstraintSense::LessEqual => value / bound - 1.0,
        ConstraintSense::GreaterEqual => 1.0 - value / bound,
    })
}

/// A constraint together with its gradient, in normalised form.
///
/// `value` is the normalised value of [`normalized_constraint_value`]
/// (negative feasible, zero at the boundary).  `gradient` is the derivative
/// of the *raw* response with respect to the design variables; the sign of a
/// `GE` constraint therefore does not need to be flipped because the
/// projection subspace is insensitive to the normal's orientation and the
/// sign rule below uses `sense`.
#[derive(Debug, Clone, PartialEq)]
pub struct ConstraintGradient {
    /// Normalised constraint value (`<= 0` is feasible).
    pub value: f64,
    /// Derivative of the raw response.
    pub gradient: Vec<f64>,
    /// Original `LE`/`GE` sense.
    pub sense: ConstraintSense,
    /// For geometric/linear constraints (`MAXMEMBERSIZE`, nodal fixations)
    /// CalculiX uses a unit basis vector as the normal.  It stores the index
    /// of the design variable; `None` means a nonlinear response.
    pub linear_variable: Option<usize>,
}

impl ConstraintGradient {
    /// Creates a nonlinear constraint gradient.
    pub fn nonlinear(
        value: f64,
        gradient: Vec<f64>,
        sense: ConstraintSense,
    ) -> Result<Self, OptError> {
        if !value.is_finite() {
            return Err(OptError::NonFinite("constraint value"));
        }
        if gradient.is_empty() {
            return Err(OptError::Empty("constraint gradient"));
        }
        if gradient.iter().any(|component| !component.is_finite()) {
            return Err(OptError::NonFinite("constraint gradient"));
        }
        Ok(Self {
            value,
            gradient,
            sense,
            linear_variable: None,
        })
    }

    /// Creates a linear constraint whose normal is the unit vector `e_index`.
    pub fn linear(
        value: f64,
        index: usize,
        size: usize,
        sense: ConstraintSense,
    ) -> Result<Self, OptError> {
        if index >= size {
            return Err(OptError::DimensionMismatch {
                context: "linear constraint variable",
                expected: size,
                got: index + 1,
            });
        }
        let mut gradient = vec![0.0; size];
        gradient[index] = 1.0;
        Self::nonlinear(value, gradient, sense)
    }

    /// Active when the normalised value is non-negative (`checkconstraint.f`).
    pub fn is_active(&self, tolerance: f64) -> bool {
        self.value >= -tolerance
    }
}

/// Result of one gradient-projection step.
#[derive(Debug, Clone, PartialEq)]
pub struct FeasibleDirection {
    /// Descent direction with `max_j |direction_j| = 1`.
    pub direction: Vec<f64>,
    /// Complement of the projection before the max-norm scaling.  Its norm
    /// is the first-order descent predicted by the linear model.
    pub projected: Vec<f64>,
    /// Constraint-correction term `N(NᵀN)⁻¹v` of `projectgrad.f`, where
    /// `v_i = max(0, normalised_value_i)` is the violation of the active
    /// constraints.  It is written as `DFDSCORR` by `frd_sen.c` and is not
    /// added to the feasible direction.
    pub correction: Vec<f64>,
    /// Indices of the constraints in the final active set.
    pub active: Vec<usize>,
    /// Lagrange multipliers of the final active set, in `active` order.
    pub multipliers: Vec<f64>,
    /// Number of active-set re-solves.
    pub iterations: usize,
}

impl FeasibleDirection {
    /// Infinity norm of the unscaled projected gradient.
    pub fn projected_norm(&self) -> f64 {
        self.projected
            .iter()
            .copied()
            .fold(0.0_f64, |acc, value| acc.max(value.abs()))
    }
}

/// Unit Euclidean norm, returning `None` for a zero vector.
fn unit_length(vector: &[f64]) -> Option<Vec<f64>> {
    let norm = vector.iter().map(|value| value * value).sum::<f64>().sqrt();
    if norm <= 0.0 || !norm.is_finite() {
        return None;
    }
    Some(vector.iter().map(|value| value / norm).collect())
}

/// Normal vector of an active constraint (`nmatrix.f`).
///
/// Nonlinear responses are scaled to unit length; linear constraints use the
/// unit basis vector of the design variable.
fn active_normal(constraint: &ConstraintGradient) -> Result<Vec<f64>, OptError> {
    if let Some(index) = constraint.linear_variable {
        let mut normal = vec![0.0; constraint.gradient.len()];
        normal[index] = 1.0;
        Ok(normal)
    } else {
        unit_length(&constraint.gradient)
            .ok_or(OptError::Message("zero constraint gradient".into()))
    }
}

/// Computes the feasible direction by gradient projection.
///
/// `objective_descent` is the scaled sensitivity of the objective *after* the
/// minimisation sign flip of `scalesen.f` (`iscaleflag=3`), i.e. `-∇f` for a
/// minimisation problem.  This is a direct translation of the active-set loop
/// of `gradientprojection.c` for a *given* set of linearised constraints; it
/// does not evaluate the responses.  Steps:
///
/// 1. scale the descent vector to unit Euclidean length;
/// 2. start from every constraint whose normalised value is non-negative;
/// 3. solve `(NᵀN) x = Nᵀ b`, form `p = N x` and the multipliers `λ = -x`;
/// 4. drop constraints whose multiplier points into the feasible side
///    (`LE`: `λ >= 0`, `GE`: `λ <= 0`) and repeat;
/// 5. return `b - p`, scaled so that its largest component is one.
pub fn gradient_projection_direction(
    objective_descent: &[f64],
    constraints: &[ConstraintGradient],
    tolerance: f64,
) -> Result<FeasibleDirection, OptError> {
    let n = objective_descent.len();
    if n == 0 {
        return Err(OptError::Empty("objective gradient"));
    }
    if !tolerance.is_finite() || tolerance < 0.0 {
        return Err(OptError::Message(
            "active-set tolerance must be finite and non-negative".into(),
        ));
    }
    if objective_descent.iter().any(|value| !value.is_finite()) {
        return Err(OptError::NonFinite("objective gradient"));
    }
    for constraint in constraints {
        if constraint.gradient.len() != n {
            return Err(OptError::DimensionMismatch {
                context: "constraint gradient",
                expected: n,
                got: constraint.gradient.len(),
            });
        }
        if let Some(variable) = constraint.linear_variable
            && variable >= n
        {
            return Err(OptError::DimensionMismatch {
                context: "linear constraint variable",
                expected: n,
                got: variable + 1,
            });
        }
    }

    let Some(b) = unit_length(objective_descent) else {
        // A zero objective gradient is a stationary point.
        return Ok(FeasibleDirection {
            direction: vec![0.0; n],
            projected: vec![0.0; n],
            correction: vec![0.0; n],
            active: Vec::new(),
            multipliers: Vec::new(),
            iterations: 0,
        });
    };

    let mut active: Vec<usize> = (0..constraints.len())
        .filter(|&index| constraints[index].is_active(tolerance))
        .collect();
    let mut multipliers = Vec::new();
    let mut iterations = 0usize;
    let max_rounds = constraints.len() + 2;

    loop {
        iterations += 1;
        if active.is_empty() {
            multipliers.clear();
            break;
        }

        let normals = active
            .iter()
            .map(|&index| active_normal(&constraints[index]))
            .collect::<Result<Vec<_>, _>>()?;
        let m = normals.len();

        // Dense (NᵀN) and (Nᵀ b); the active set is normally tiny.
        let mut gram = vec![vec![0.0; m]; m];
        let mut rhs = vec![0.0; m];
        for i in 0..m {
            for j in 0..m {
                gram[i][j] = normals[i]
                    .iter()
                    .zip(normals[j].iter())
                    .map(|(left, right)| left * right)
                    .sum();
            }
            rhs[i] = normals[i]
                .iter()
                .zip(b.iter())
                .map(|(normal, value)| normal * value)
                .sum();
        }

        let x = solve_dense(&gram, &rhs)?;
        let lambda: Vec<f64> = x.iter().map(|value| -value).collect();

        let mut next = Vec::with_capacity(m);
        let mut next_multipliers = Vec::with_capacity(m);
        for (position, &index) in active.iter().enumerate() {
            let multiplier = lambda[position];
            let keep = match constraints[index].sense {
                ConstraintSense::LessEqual => multiplier < 0.0,
                ConstraintSense::GreaterEqual => multiplier > 0.0,
            };
            if keep {
                next.push(index);
                next_multipliers.push(multiplier);
            }
        }

        multipliers = next_multipliers;
        if next.len() == active.len() {
            active = next;
            break;
        }
        active = next;
        if iterations >= max_rounds {
            return Err(OptError::Subproblem(
                "active set did not stabilise in the gradient projection".into(),
            ));
        }
    }

    // Recompute the projection for the final active set (or take b when the
    // active set is empty).
    let mut projected = vec![0.0; n];
    let mut correction = vec![0.0; n];
    if !active.is_empty() {
        let normals = active
            .iter()
            .map(|&index| active_normal(&constraints[index]))
            .collect::<Result<Vec<_>, _>>()?;
        let m = normals.len();
        let mut gram = vec![vec![0.0; m]; m];
        let mut rhs = vec![0.0; m];
        for i in 0..m {
            for j in 0..m {
                gram[i][j] = normals[i]
                    .iter()
                    .zip(normals[j].iter())
                    .map(|(left, right)| left * right)
                    .sum();
            }
            rhs[i] = normals[i]
                .iter()
                .zip(b.iter())
                .map(|(normal, value)| normal * value)
                .sum();
        }
        let x = solve_dense(&gram, &rhs)?;
        for (normal, coefficient) in normals.iter().zip(x.iter()) {
            for (value, component) in projected.iter_mut().zip(normal.iter()) {
                *value += coefficient * component;
            }
        }

        // Correction term of `projectgrad.f`: N(NᵀN)⁻¹v with the positive
        // normalised violations.  It is only non-zero for an infeasible
        // start (the outer driver requires a feasible start).
        let violations: Vec<f64> = active
            .iter()
            .map(|&index| constraints[index].value.max(0.0))
            .collect();
        if violations.iter().any(|value| *value > 0.0) {
            let y = solve_dense(&gram, &violations)?;
            for (normal, coefficient) in normals.iter().zip(y.iter()) {
                for (value, component) in correction.iter_mut().zip(normal.iter()) {
                    *value += coefficient * component;
                }
            }
        }
    }

    let mut complement: Vec<f64> = b
        .iter()
        .zip(projected.iter())
        .map(|(value, projection)| value - projection)
        .collect();
    let max_abs = complement
        .iter()
        .copied()
        .fold(0.0_f64, |acc, value| acc.max(value.abs()));
    if max_abs > 0.0 {
        for value in &mut complement {
            *value /= max_abs;
        }
    }

    Ok(FeasibleDirection {
        direction: complement,
        projected: b
            .iter()
            .zip(projected.iter())
            .map(|(value, projection)| value - projection)
            .collect(),
        correction,
        active,
        multipliers,
        iterations,
    })
}

/// Gradient-descent (interior-point) direction of `calcfeasibledirection_gd.f`.
///
/// The original assembles all constraint gradients into `gradproj(1)` with
/// `constassembly.f`, copies the objective sensitivity (already negated for a
/// minimisation by `scalesen.f`) to `gradproj(2)`, and forms
///
/// ```text
/// s = g_objective - xi * g_constraints
/// ```
///
/// with the fixed `xi = 0.98` of the Fortran.  The result is scaled to unit
/// Euclidean length, exactly like the `dd = sqrt(sum s²)` normalisation of
/// the routine.  The mesh-specific assembly of `g_constraints` is left to
/// the caller; this function is the mesh-independent part.
pub fn gradient_descent_direction(
    objective_sensitivity: &[f64],
    assembled_constraint_gradient: &[f64],
    xi: f64,
) -> Result<Vec<f64>, OptError> {
    let n = objective_sensitivity.len();
    if n == 0 || assembled_constraint_gradient.len() != n {
        return Err(OptError::DimensionMismatch {
            context: "gradient-descent direction",
            expected: n,
            got: assembled_constraint_gradient.len(),
        });
    }
    if !xi.is_finite() || !objective_sensitivity.iter().all(|value| value.is_finite()) {
        return Err(OptError::NonFinite("gradient-descent direction"));
    }
    let mut direction: Vec<f64> = objective_sensitivity
        .iter()
        .zip(assembled_constraint_gradient.iter())
        .map(|(objective, constraint)| objective - xi * constraint)
        .collect();
    let norm = direction
        .iter()
        .map(|value| value * value)
        .sum::<f64>()
        .sqrt();
    if norm > 0.0 {
        for value in &mut direction {
            *value /= norm;
        }
    }
    Ok(direction)
}

/// Dense Gaussian elimination with partial pivoting for `A x = b`.
fn solve_dense(matrix: &[Vec<f64>], rhs: &[f64]) -> Result<Vec<f64>, OptError> {
    let n = rhs.len();
    if matrix.len() != n || matrix.iter().any(|row| row.len() != n) {
        return Err(OptError::Subproblem(
            "constraint normal matrix is not square".into(),
        ));
    }
    let mut a = matrix.to_vec();
    let mut b = rhs.to_vec();
    let eps = 1e-14;
    for column in 0..n {
        let pivot = (column..n)
            .max_by(|&left, &right| a[left][column].abs().total_cmp(&a[right][column].abs()))
            .unwrap_or(column);
        if a[pivot][column].abs() <= eps {
            return Err(OptError::Subproblem(
                "singular active-constraint normal matrix".into(),
            ));
        }
        a.swap(column, pivot);
        b.swap(column, pivot);
        let diagonal = a[column][column];
        for value in &mut a[column][column..] {
            *value /= diagonal;
        }
        b[column] /= diagonal;
        for row in 0..n {
            if row == column {
                continue;
            }
            let factor = a[row][column];
            if factor == 0.0 {
                continue;
            }
            for index in column..n {
                a[row][index] -= factor * a[column][index];
            }
            b[row] -= factor * b[column];
        }
    }
    Ok(b)
}

/// Options of [`optimize_feasible_direction`].
#[derive(Debug, Clone, PartialEq)]
pub struct FeasibleOptions {
    /// Maximum number of outer iterations.
    pub max_iterations: usize,
    /// Mesh-modification size (the second line of `*FEASIBLE DIRECTION`).
    /// It is the absolute change of a design variable when the unit
    /// direction component is one (`writeinputdeck2.f`).
    pub move_limit: f64,
    /// Optional move limit as a fraction of the variable's bound range,
    /// applied on top of `move_limit`.
    pub move_limit_fraction: Option<f64>,
    /// Convergence tolerance on the projected gradient and on the step.
    pub tolerance: f64,
    /// Admissible normalised constraint violation at accepted points.
    pub constraint_tolerance: f64,
    /// Tolerance below which a normalised constraint value counts as active.
    pub active_tolerance: f64,
    /// Relative finite-difference step: `h_j = fd_step * max(1, |x_j|)`.
    pub fd_step: f64,
    /// Maximum number of line-search halvings per iteration.
    pub max_backtracks: usize,
}

impl Default for FeasibleOptions {
    fn default() -> Self {
        Self {
            max_iterations: 100,
            move_limit: 0.1,
            move_limit_fraction: None,
            tolerance: 1e-8,
            constraint_tolerance: 1e-8,
            active_tolerance: 1e-10,
            fd_step: 1e-6,
            max_backtracks: 24,
        }
    }
}

impl FeasibleOptions {
    fn validate(&self) -> Result<(), OptError> {
        if self.max_iterations == 0 {
            return Err(OptError::Message(
                "max_iterations must be at least one".into(),
            ));
        }
        if !self.move_limit.is_finite() || self.move_limit <= 0.0 {
            return Err(OptError::Message(
                "move_limit must be finite and positive".into(),
            ));
        }
        if let Some(fraction) = self.move_limit_fraction
            && (!fraction.is_finite() || fraction <= 0.0)
        {
            return Err(OptError::Message(
                "move_limit_fraction must be finite and positive".into(),
            ));
        }
        if !self.tolerance.is_finite() || self.tolerance <= 0.0 {
            return Err(OptError::Message(
                "tolerance must be finite and positive".into(),
            ));
        }
        if !self.constraint_tolerance.is_finite() || self.constraint_tolerance < 0.0 {
            return Err(OptError::Message(
                "constraint_tolerance must be finite and non-negative".into(),
            ));
        }
        if !self.active_tolerance.is_finite() || self.active_tolerance < 0.0 {
            return Err(OptError::Message(
                "active_tolerance must be finite and non-negative".into(),
            ));
        }
        if !self.fd_step.is_finite() || self.fd_step <= 0.0 {
            return Err(OptError::Message(
                "fd_step must be finite and positive".into(),
            ));
        }
        Ok(())
    }
}

/// One constraint of a [`optimize_feasible_direction`] problem.
pub struct FeasibleConstraint<'a> {
    /// Raw response evaluation (finite-element or analytic).
    pub function: &'a dyn Fn(&[f64]) -> Result<f64, OptError>,
    /// Original `LE`/`GE` sense.
    pub sense: ConstraintSense,
    /// Constraint bound.
    pub bound: f64,
    /// `Some(j)` for a geometric/linear constraint whose normal is `e_j`
    /// (the design variable index), as in `checkconstraint.f`.
    pub linear_variable: Option<usize>,
}

/// One accepted iteration of [`optimize_feasible_direction`].
#[derive(Debug, Clone, PartialEq)]
pub struct FeasibleIteration {
    /// 1-based iteration.
    pub iteration: usize,
    /// Design after the step.
    pub x: Vec<f64>,
    /// Objective at `x`.
    pub objective: f64,
    /// Normalised constraints at `x` (`<= 0` feasible).
    pub constraints: Vec<f64>,
    /// Infinity norm of the accepted change of the design variables.
    pub step: f64,
    /// Active constraints and their multipliers at the point where the
    /// direction was computed.
    pub active: Vec<usize>,
    pub multipliers: Vec<f64>,
}

/// Result of [`optimize_feasible_direction`].
#[derive(Debug, Clone, PartialEq)]
pub struct FeasibleResult {
    pub x: Vec<f64>,
    pub objective: f64,
    pub constraints: Vec<f64>,
    pub iterations: usize,
    pub converged: bool,
    pub history: Vec<FeasibleIteration>,
    pub active: Vec<usize>,
    pub multipliers: Vec<f64>,
}

type Objective<'a> = dyn Fn(&[f64]) -> Result<f64, OptError> + 'a;

/// Minimises `objective` subject to inequalities by repeated gradient
/// projection.
///
/// At every iteration the constraints are linearised at the current design
/// point, the projected direction is computed by
/// [`gradient_projection_direction`] (the `feasibledirection.c` algorithm),
/// the step is limited by the mesh-modification size/move limits and by the
/// box bounds, and a backtracking line search accepts the step only when the
/// nonlinear constraints remain satisfied and the objective decreases.
///
/// The initial point must be feasible in the normalised sense (within
/// `opts.constraint_tolerance`); otherwise [`OptError::InfeasibleStart`] is
/// returned, mirroring the gradient-projection starting-point requirement of
/// the manual.
pub fn optimize_feasible_direction(
    objective: &Objective<'_>,
    constraints: &[FeasibleConstraint<'_>],
    x0: &[f64],
    lower: &[f64],
    upper: &[f64],
    opts: &FeasibleOptions,
) -> Result<FeasibleResult, OptError> {
    opts.validate()?;
    let n = x0.len();
    if n == 0 {
        return Err(OptError::Empty("design vector"));
    }
    if lower.len() != n || upper.len() != n {
        return Err(OptError::DimensionMismatch {
            context: "feasible-direction bounds",
            expected: n,
            got: if lower.len() != n {
                lower.len()
            } else {
                upper.len()
            },
        });
    }
    for j in 0..n {
        if !lower[j].is_finite() || !upper[j].is_finite() || lower[j] > upper[j] {
            return Err(OptError::InvalidBounds {
                index: j,
                name: format!("x{j}"),
                lower: lower[j],
                upper: upper[j],
            });
        }
        if !x0[j].is_finite() {
            return Err(OptError::NonFiniteVariable {
                index: j,
                name: format!("x{j}"),
            });
        }
        if x0[j] < lower[j] || x0[j] > upper[j] {
            return Err(OptError::StartOutsideBounds {
                index: j,
                name: format!("x{j}"),
                value: x0[j],
                lower: lower[j],
                upper: upper[j],
            });
        }
    }
    for constraint in constraints {
        if !constraint.bound.is_finite() || constraint.bound == 0.0 {
            return Err(OptError::Message(
                "constraint bound must be finite and non-zero".into(),
            ));
        }
    }

    let mut x = x0.to_vec();
    let mut f = evaluate(objective, &x, "objective")?;
    let mut g = evaluate_constraints(constraints, &x)?;
    check_start_feasible(&g, opts.constraint_tolerance)?;

    let mut history = Vec::new();
    let mut iterations = 0usize;
    let mut active = Vec::new();
    let mut multipliers = Vec::new();
    let mut converged = false;

    for iteration in 1..=opts.max_iterations {
        let grad_f = gradient(objective, &x, opts.fd_step)?;
        // `scalesen.f` (`iscaleflag=3`) flips the sign of a minimisation
        // objective before the projection.
        let mut descent: Vec<f64> = grad_f.iter().map(|value| -value).collect();
        // Bounds behave like active geometric constraints: a descent
        // component that points out of the box is removed before the
        // projection.
        for j in 0..n {
            let range = upper[j] - lower[j];
            let slack = 1e-12 * (1.0 + range);
            if (x[j] - lower[j] <= slack && descent[j] < 0.0)
                || (upper[j] - x[j] <= slack && descent[j] > 0.0)
            {
                descent[j] = 0.0;
            }
        }
        let mut constraint_gradients = Vec::with_capacity(constraints.len());
        for (index, constraint) in constraints.iter().enumerate() {
            let gradient = if let Some(variable) = constraint.linear_variable {
                let mut unit = vec![0.0; n];
                if variable >= n {
                    return Err(OptError::DimensionMismatch {
                        context: "linear constraint variable",
                        expected: n,
                        got: variable + 1,
                    });
                }
                unit[variable] = 1.0;
                unit
            } else {
                gradient(constraint.function, &x, opts.fd_step)?
            };
            constraint_gradients.push(ConstraintGradient {
                value: g[index],
                gradient,
                sense: constraint.sense,
                linear_variable: constraint.linear_variable,
            });
        }

        let feasible =
            gradient_projection_direction(&descent, &constraint_gradients, opts.active_tolerance)?;
        active = feasible.active.clone();
        multipliers = feasible.multipliers.clone();

        // A vanishing *scaled* projected gradient certifies the KKT
        // conditions of the linearised problem.  `direction` is normalised,
        // so test the bound-projected descent itself; its magnitude is the
        // first-order decrease available per unit step.
        let descent_inf = inf_norm(&descent);
        if descent_inf <= opts.tolerance * (1.0 + f.abs()) {
            converged = true;
            break;
        }

        // Largest admissible step for each component: mesh modification
        // size, optional relative move limit and the distance to the box
        // bounds in the direction of motion.
        let mut alpha_max = f64::INFINITY;
        for j in 0..n {
            let component = feasible.direction[j].abs();
            if component <= 0.0 {
                continue;
            }
            let mut limit = opts.move_limit;
            if let Some(fraction) = opts.move_limit_fraction {
                limit = limit.min(fraction * (upper[j] - lower[j]));
            }
            let room = if feasible.direction[j] > 0.0 {
                upper[j] - x[j]
            } else {
                x[j] - lower[j]
            };
            let allowed = limit.min(room);
            alpha_max = alpha_max.min(allowed / component);
        }
        if !alpha_max.is_finite() || alpha_max <= 0.0 {
            // All admissible components are frozen or at a bound.
            converged = true;
            break;
        }

        let mut step = alpha_max;
        let mut accepted = false;
        let mut x_trial = x.clone();
        let mut f_trial = f;
        let mut g_trial = g.clone();
        for backtrack in 0..=opts.max_backtracks {
            x_trial = x
                .iter()
                .zip(feasible.direction.iter())
                .map(|(value, delta)| value + step * delta)
                .collect::<Vec<_>>();
            clamp_to_bounds(&mut x_trial, lower, upper);
            g_trial = evaluate_constraints(constraints, &x_trial)?;
            if g_trial
                .iter()
                .any(|value| *value > opts.constraint_tolerance)
            {
                if backtrack < opts.max_backtracks {
                    step *= 0.5;
                    continue;
                }
                break;
            }
            f_trial = evaluate(objective, &x_trial, "objective")?;
            if f_trial < f {
                accepted = true;
                break;
            }
            if backtrack < opts.max_backtracks {
                step *= 0.5;
            }
        }

        let accepted_step = step
            * feasible
                .direction
                .iter()
                .copied()
                .fold(0.0_f64, |acc, value| acc.max(value.abs()));
        if !accepted {
            // The finite-difference gradient has an accuracy floor.  When the
            // line search exhausts at a feasible point without a measurable
            // objective change, the point is stationary to within that floor.
            let feasible_trial = g_trial
                .iter()
                .all(|value| *value <= opts.constraint_tolerance);
            let stagnation = feasible_trial
                && (f_trial - f).abs() <= opts.tolerance.max(f64::EPSILON).sqrt() * (1.0 + f.abs());
            if stagnation || accepted_step <= opts.tolerance * (1.0 + inf_norm(&x)) {
                converged = true;
                break;
            }
            return Err(OptError::NotConverged {
                iterations: iteration,
                step: accepted_step,
                objective: f,
            });
        }

        x = x_trial;
        f = f_trial;
        g = g_trial;
        iterations = iteration;
        history.push(FeasibleIteration {
            iteration,
            x: x.clone(),
            objective: f,
            constraints: g.clone(),
            step: accepted_step,
            active: active.clone(),
            multipliers: multipliers.clone(),
        });

        if accepted_step <= opts.tolerance * (1.0 + inf_norm(&x)) {
            converged = true;
            break;
        }
    }

    if !converged {
        let last_step = history.last().map_or(0.0, |entry| entry.step);
        return Err(OptError::NotConverged {
            iterations,
            step: last_step,
            objective: f,
        });
    }

    Ok(FeasibleResult {
        x,
        objective: f,
        constraints: g,
        iterations,
        converged: true,
        history,
        active,
        multipliers,
    })
}

fn evaluate(function: &Objective<'_>, x: &[f64], what: &'static str) -> Result<f64, OptError> {
    let value = function(x)?;
    if !value.is_finite() {
        return Err(OptError::NonFinite(what));
    }
    Ok(value)
}

fn evaluate_constraints(
    constraints: &[FeasibleConstraint<'_>],
    x: &[f64],
) -> Result<Vec<f64>, OptError> {
    let mut values = Vec::with_capacity(constraints.len());
    for constraint in constraints {
        let raw = (constraint.function)(x)?;
        values.push(normalized_constraint_value(
            raw,
            constraint.bound,
            constraint.sense,
        )?);
    }
    Ok(values)
}

fn check_start_feasible(g: &[f64], tolerance: f64) -> Result<(), OptError> {
    if let Some((index, value)) = g.iter().enumerate().find(|(_, value)| **value > tolerance) {
        return Err(OptError::InfeasibleStart {
            index,
            value: *value,
            tolerance,
        });
    }
    Ok(())
}

fn gradient(
    function: &(dyn Fn(&[f64]) -> Result<f64, OptError> + '_),
    x: &[f64],
    fd_step: f64,
) -> Result<Vec<f64>, OptError> {
    let mut work = x.to_vec();
    let mut result = vec![0.0; x.len()];
    for j in 0..x.len() {
        let h = fd_step * (1.0 + x[j].abs());
        let original = work[j];
        work[j] = original + h;
        let plus = function(&work)?;
        work[j] = original - h;
        let minus = function(&work)?;
        work[j] = original;
        if !plus.is_finite() || !minus.is_finite() {
            return Err(OptError::NonFinite("feasible-direction gradient"));
        }
        result[j] = (plus - minus) / (2.0 * h);
        if !result[j].is_finite() {
            return Err(OptError::NonFinite("feasible-direction gradient"));
        }
    }
    Ok(result)
}

fn inf_norm(values: &[f64]) -> f64 {
    values
        .iter()
        .copied()
        .fold(0.0_f64, |acc, value| acc.max(value.abs()))
}

fn clamp_to_bounds(x: &mut [f64], lower: &[f64], upper: &[f64]) {
    for j in 0..x.len() {
        x[j] = x[j].clamp(lower[j], upper[j]);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn projection_removes_the_active_normal() {
        let objective = [1.0, 1.0];
        let constraints =
            [
                ConstraintGradient::nonlinear(0.0, vec![1.0, 1.0], ConstraintSense::LessEqual)
                    .unwrap(),
            ];
        let result = gradient_projection_direction(&objective, &constraints, 1e-12).unwrap();
        assert!(result.direction.iter().all(|value| value.abs() < 1e-12));
        assert_eq!(result.active, vec![0]);
        assert!(result.multipliers[0] < 0.0);
    }

    #[test]
    fn projection_keeps_the_tangential_component() {
        let objective = [1.0, -1.0];
        let constraints =
            [
                ConstraintGradient::nonlinear(0.0, vec![1.0, 1.0], ConstraintSense::LessEqual)
                    .unwrap(),
            ];
        let result = gradient_projection_direction(&objective, &constraints, 1e-12).unwrap();
        let norm = (result.direction[0] * result.direction[0]
            + result.direction[1] * result.direction[1])
            .sqrt();
        assert!((result.direction[0] / norm - 2.0_f64.sqrt() / 2.0).abs() < 1e-12);
        assert!((result.direction[1] / norm + 2.0_f64.sqrt() / 2.0).abs() < 1e-12);
    }

    #[test]
    fn wrong_sign_multiplier_removes_the_constraint() {
        // g = -x0 <= 0 is the feasible half-space x0 >= 0.  At x0 = 0 with
        // the objective gradient (1, 0) the constraint normal points in the
        // direction of descent, so the multiplier has the wrong sign and the
        // constraint must be dropped.
        let objective = [1.0, 0.0];
        let constraints =
            [
                ConstraintGradient::nonlinear(0.0, vec![-1.0, 0.0], ConstraintSense::LessEqual)
                    .unwrap(),
            ];
        let result = gradient_projection_direction(&objective, &constraints, 1e-12).unwrap();
        assert!((result.direction[0] - 1.0).abs() < 1e-12);
        assert!(result.direction[1].abs() < 1e-12);
        assert!(result.active.is_empty());
    }

    #[test]
    fn correction_term_follows_projectgrad() {
        let descent = [1.0, 0.0];
        let constraints =
            [
                ConstraintGradient::nonlinear(0.1, vec![1.0, 0.0], ConstraintSense::LessEqual)
                    .unwrap(),
            ];
        let result = gradient_projection_direction(&descent, &constraints, 1e-12).unwrap();
        assert!((result.correction[0] - 0.1).abs() < 1e-12);
        assert!(result.correction[1].abs() < 1e-12);
        assert!(result.direction.iter().all(|value| value.abs() < 1e-12));
    }

    #[test]
    fn gradient_descent_combines_the_assembled_constraint_gradient() {
        let objective = [1.0, 0.0];
        let constraints = [0.0, 1.0];
        let direction = gradient_descent_direction(&objective, &constraints, 0.5).unwrap();
        let norm = (direction[0] * direction[0] + direction[1] * direction[1]).sqrt();
        assert!((norm - 1.0).abs() < 1e-15);
        assert!((direction[1] / direction[0] + 0.5).abs() < 1e-15);
    }

    #[test]
    fn normalized_values_follow_checkconstraint() {
        assert!(
            (normalized_constraint_value(0.5, 1.0, ConstraintSense::LessEqual).unwrap() + 0.5)
                .abs()
                < 1e-15
        );
        assert!(
            (normalized_constraint_value(1.0, 1.0, ConstraintSense::LessEqual).unwrap()).abs()
                < 1e-15
        );
        assert!(
            (normalized_constraint_value(0.5, 1.0, ConstraintSense::GreaterEqual).unwrap() - 0.5)
                .abs()
                < 1e-15
        );
        assert!(normalized_constraint_value(0.5, 0.0, ConstraintSense::LessEqual).is_err());
    }
}
