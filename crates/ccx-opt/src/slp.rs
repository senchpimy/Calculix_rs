//! Sequential linear programming (SLP) with move limits.
//!
//! Original sources followed
//! -------------------------
//!
//! * `src/feasibledirection.c` — the feasible-direction step of a CalculiX
//!   optimisation.  The manual describes the current implementation as a
//!   steepest-descent / gradient-projection step whose size is the mesh
//!   modification size given on `*FEASIBLE DIRECTION`.
//! * `src/checkconstraint.f`, `src/calcfeasibledirection_gp.f`,
//!   `src/gradientprojection.f` — active-set treatment of the constraints.
//! * `doc/CalculiX.tex`, section "Optimization of a simply supported beam" and
//!   subsection `*FEASIBLE DIRECTION` — constraints are linearised at every
//!   iteration; the linearisation means that a constraint is not satisfied
//!   exactly after a finite step.
//!
//! The wave-4 contract asks for a reusable numerical SLP driver rather than
//! the mesh-specific CalculiX step.  The problem solved here is
//!
//! ```text
//! minimise    f(x)
//! subject to  g_i(x) <= 0,  i = 0..m-1
//!             lower_j <= x_j <= upper_j
//! ```
//!
//! At every iteration the responses are linearised,
//!
//! ```text
//! f(x+d) ~= f(x) + grad f . d
//! g_i(x+d) ~= g_i(x) + grad g_i . d <= 0,
//! ```
//!
//! and the resulting linear program is solved exactly by a dense simplex
//! method, restricted by move limits `|d_j| <= ml_j` and by the global bounds.
//! A backtracking line search shrinks the step if the nonlinear constraint is
//! violated or the objective does not decrease.  A zero first-order
//! prediction (`grad f . d >= 0`) certifies the KKT conditions of the
//! linearised problem, which is the convergence test.
//!
//! The gradients are obtained by central finite differences
//! ([`crate::finite_difference_sensitivity`]); the integration layer can later
//! replace this driver by one that consumes the adjoint sensitivities from
//! `stress_sen_dx.c` directly.

use crate::error::OptError;

/// Options of [`optimize_slp`].
#[derive(Debug, Clone, PartialEq)]
pub struct OptOptions {
    /// Maximum number of SLP iterations.
    pub max_iterations: usize,
    /// Move limit as a fraction of each variable's bound range.
    ///
    /// `ml_j = move_limit_fraction * (upper_j - lower_j)`.  The default of
    /// `0.1` corresponds to the 10 % mesh modification size used in the
    /// `opt1.inp` example (`*FEASIBLE DIRECTION` value `0.1`).
    pub move_limit_fraction: f64,
    /// Optional absolute cap on the move limit (in design-variable units).
    pub move_limit_abs: Option<f64>,
    /// Convergence tolerance on the step and on the first-order prediction.
    pub tolerance: f64,
    /// Admissible absolute violation of the constraints at accepted points.
    pub constraint_tolerance: f64,
    /// Relative finite-difference step: `h_j = fd_step * max(1, |x_j|)`.
    pub fd_step: f64,
    /// Maximum number of step halvings per iteration.
    pub max_backtracks: usize,
}

impl Default for OptOptions {
    fn default() -> Self {
        Self {
            max_iterations: 200,
            move_limit_fraction: 0.1,
            move_limit_abs: None,
            tolerance: 1e-8,
            constraint_tolerance: 1e-8,
            fd_step: 1e-6,
            max_backtracks: 24,
        }
    }
}

impl OptOptions {
    fn validate(&self) -> Result<(), OptError> {
        if self.max_iterations == 0 {
            return Err(OptError::Message(
                "max_iterations must be at least one".into(),
            ));
        }
        if !self.move_limit_fraction.is_finite() || self.move_limit_fraction <= 0.0 {
            return Err(OptError::Message(
                "move_limit_fraction must be finite and positive".into(),
            ));
        }
        if let Some(cap) = self.move_limit_abs
            && (!cap.is_finite() || cap <= 0.0)
        {
            return Err(OptError::Message(
                "move_limit_abs must be finite and positive".into(),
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
        if !self.fd_step.is_finite() || self.fd_step <= 0.0 {
            return Err(OptError::Message(
                "fd_step must be finite and positive".into(),
            ));
        }
        Ok(())
    }
}

/// One accepted SLP iteration.
#[derive(Debug, Clone, PartialEq)]
pub struct OptIteration {
    /// 1-based iteration count.
    pub iteration: usize,
    /// Design after the step.
    pub x: Vec<f64>,
    /// Objective at `x`.
    pub objective: f64,
    /// Constraints at `x` (values <= 0 are feasible).
    pub constraints: Vec<f64>,
    /// Infinity norm of the accepted step.
    pub step: f64,
    /// Infinity norm of the move limits used in this iteration.
    pub move_limit: f64,
}

/// Result of [`optimize_slp`].
#[derive(Debug, Clone, PartialEq)]
pub struct OptResult {
    /// Final design point.
    pub x: Vec<f64>,
    /// Final objective value.
    pub objective: f64,
    /// Final constraint values (each must be <= 0).
    pub constraints: Vec<f64>,
    /// Number of accepted iterations.
    pub iterations: usize,
    /// Always `true` for a returned result; non-convergence is an error.
    pub converged: bool,
    /// Accepted iterations, in order.
    pub history: Vec<OptIteration>,
}

type Objective<'a> = dyn Fn(&[f64]) -> Result<f64, OptError> + 'a;
type Constraint<'a> = dyn Fn(&[f64]) -> Result<f64, OptError> + 'a;

/// Minimises `objective` subject to `constraints` and box bounds by SLP.
///
/// Constraints are inequalities `g_i(x) <= 0`.  A `GE` constraint from a
/// `*CONSTRAINT` card (`g >= bound`) must be passed negated (`bound - g <= 0`),
/// which is the same convention as [`crate::DesignResponse`].
///
/// The initial point must satisfy the linear (and nonlinear) constraints
/// within `opts.constraint_tolerance`; otherwise
/// [`OptError::InfeasibleStart`] is returned.  If the iteration limit or the
/// line search cannot produce a further descent step, the routine returns
/// [`OptError::NotConverged`].  All returned designs respect the box bounds and
/// every recorded step respects the move limit of its iteration.
pub fn optimize_slp(
    objective: &Objective<'_>,
    constraints: &[Box<Constraint<'_>>],
    x0: &[f64],
    lower: &[f64],
    upper: &[f64],
    opts: &OptOptions,
) -> Result<OptResult, OptError> {
    opts.validate()?;
    let n = x0.len();
    if n == 0 {
        return Err(OptError::Empty("design vector"));
    }
    if lower.len() != n || upper.len() != n {
        return Err(OptError::DimensionMismatch {
            context: "SLP bounds",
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

    let mut x = x0.to_vec();
    let mut f = evaluate(objective, &x, "objective")?;
    let mut g = evaluate_constraints(constraints, &x)?;
    check_start_feasible(&g, opts.constraint_tolerance)?;

    // Base move limits from the bound range.
    let mut base_move = Vec::with_capacity(n);
    for j in 0..n {
        let mut limit = opts.move_limit_fraction * (upper[j] - lower[j]);
        if let Some(cap) = opts.move_limit_abs {
            limit = limit.min(cap);
        }
        // A frozen variable (lower == upper) cannot move.
        if limit < 0.0 || !limit.is_finite() {
            return Err(OptError::Message("invalid move limit".into()));
        }
        base_move.push(limit);
    }

    let mut history = Vec::new();
    let mut iterations = 0usize;
    let mut converged = false;

    for iteration in 1..=opts.max_iterations {
        let grad_f = gradient(objective, &x, opts.fd_step)?;
        let mut grad_g = Vec::with_capacity(constraints.len());
        for constraint in constraints {
            grad_g.push(gradient(constraint, &x, opts.fd_step)?);
        }

        // The move limit applies symmetrically; the additional global-bound
        // rows of the subproblem handle the distance to the box bounds, which
        // may be asymmetric at a bound.
        let move_inf = base_move.iter().copied().fold(0.0_f64, f64::max);

        let direction =
            build_and_solve_subproblem(&grad_f, &grad_g, &g, &x, lower, upper, &base_move)?;

        // First-order prediction of the objective change.  If no descent is
        // possible within the move limits the KKT point has been reached.
        let predicted: f64 = grad_f
            .iter()
            .zip(direction.iter())
            .map(|(gradient, step)| gradient * step)
            .sum();
        let scale = 1.0 + f.abs();
        if predicted >= -opts.tolerance * scale {
            converged = true;
            break;
        }

        // Backtracking: the direction is halved until it is feasible and
        // decreases the objective, up to `max_backtracks` halvings.
        let mut step = 1.0;
        let mut backtracks = 0usize;
        let mut accepted = false;
        let mut x_trial;
        let mut f_trial = f;
        let mut g_trial;
        loop {
            x_trial = x
                .iter()
                .zip(direction.iter())
                .map(|(value, delta)| value + step * delta)
                .collect::<Vec<_>>();
            clamp_to_bounds(&mut x_trial, lower, upper);
            g_trial = evaluate_constraints(constraints, &x_trial)?;
            if g_trial
                .iter()
                .any(|value| *value > opts.constraint_tolerance)
            {
                if backtracks < opts.max_backtracks {
                    step *= 0.5;
                    backtracks += 1;
                    continue;
                }
                break;
            }
            f_trial = evaluate(objective, &x_trial, "objective")?;
            if f_trial < f {
                accepted = true;
                break;
            }
            if backtracks < opts.max_backtracks {
                step *= 0.5;
                backtracks += 1;
                continue;
            }
            break;
        }

        let accepted_step = step
            * direction
                .iter()
                .copied()
                .fold(0.0_f64, |acc, value| acc.max(value.abs()));
        if !accepted {
            if accepted_step <= opts.tolerance * (1.0 + inf_norm(&x)) {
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
        history.push(OptIteration {
            iteration,
            x: x.clone(),
            objective: f,
            constraints: g.clone(),
            step: accepted_step,
            move_limit: move_inf,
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

    Ok(OptResult {
        x,
        objective: f,
        constraints: g,
        iterations,
        converged: true,
        history,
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
    constraints: &[Box<Constraint<'_>>],
    x: &[f64],
) -> Result<Vec<f64>, OptError> {
    let mut values = Vec::with_capacity(constraints.len());
    for constraint in constraints {
        let value = constraint(x)?;
        if !value.is_finite() {
            return Err(OptError::NonFinite("constraint"));
        }
        values.push(value);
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

fn gradient(function: &Objective<'_>, x: &[f64], fd_step: f64) -> Result<Vec<f64>, OptError> {
    // Scale the absolute step by the variable magnitude so that the relative
    // accuracy is maintained for large coordinates.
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
            return Err(OptError::NonFinite("SLP gradient"));
        }
        result[j] = (plus - minus) / (2.0 * h);
        if !result[j].is_finite() {
            return Err(OptError::NonFinite("SLP gradient"));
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

/// Builds the linearised subproblem and solves it.
///
/// Variables are `[d+, d-]` (each non-negative) with `d = d+ - d-`.  The
/// inequalities are the linearised responses (or the exact bounds if the
/// initial point is feasible) plus the move-limit and box rows.  All
/// right-hand sides are non-negative because the current point is feasible
/// and within its bounds, so a plain primal simplex suffices.
fn build_and_solve_subproblem(
    grad_f: &[f64],
    grad_g: &[Vec<f64>],
    g: &[f64],
    x: &[f64],
    lower: &[f64],
    upper: &[f64],
    base_move: &[f64],
) -> Result<Vec<f64>, OptError> {
    let n = x.len();
    let mut a: Vec<Vec<f64>> = Vec::new();
    let mut b: Vec<f64> = Vec::new();

    for (constraint_gradient, value) in grad_g.iter().zip(g.iter()) {
        let mut row = vec![0.0; 2 * n];
        for j in 0..n {
            row[j] = constraint_gradient[j];
            row[n + j] = -constraint_gradient[j];
        }
        a.push(row);
        // The initial point is feasible up to the caller tolerance; clamp tiny
        // positive violations to zero so that the simplex starts feasible.
        b.push((-value).max(0.0));
    }

    for j in 0..n {
        let limit = base_move[j].max(0.0);
        let mut row = vec![0.0; 2 * n];
        row[j] = 1.0;
        row[n + j] = -1.0;
        a.push(row.clone());
        b.push(limit);

        row[j] = -1.0;
        row[n + j] = 1.0;
        a.push(row);
        b.push(limit);

        let mut row = vec![0.0; 2 * n];
        row[j] = 1.0;
        row[n + j] = -1.0;
        a.push(row.clone());
        b.push((upper[j] - x[j]).max(0.0));

        row[j] = -1.0;
        row[n + j] = 1.0;
        a.push(row);
        b.push((x[j] - lower[j]).max(0.0));
    }

    let mut cost = vec![0.0; 2 * n];
    for j in 0..n {
        cost[j] = grad_f[j];
        cost[n + j] = -grad_f[j];
    }

    let solution = solve_lp(&cost, &a, &b)?;
    let mut direction = vec![0.0; n];
    for j in 0..n {
        direction[j] = solution[j] - solution[n + j];
        if !direction[j].is_finite() {
            return Err(OptError::Subproblem("non-finite LP direction".into()));
        }
    }
    Ok(direction)
}

/// Dense primal simplex for `min c.x` subject to `A x <= b`, `x >= 0`,
/// with `b >= 0`.
fn solve_lp(c: &[f64], a: &[Vec<f64>], b: &[f64]) -> Result<Vec<f64>, OptError> {
    let n = c.len();
    let m = b.len();
    let columns = n + m;
    if a.len() != m || a.iter().any(|row| row.len() != n) {
        return Err(OptError::Subproblem(
            "LP matrix dimensions are inconsistent".into(),
        ));
    }

    // Tableau rows: A | I | rhs; objective row below.
    let mut tableau = vec![vec![0.0; columns + 1]; m + 1];
    for i in 0..m {
        tableau[i][..n].copy_from_slice(&a[i]);
        tableau[i][n + i] = 1.0;
        tableau[i][columns] = b[i].max(0.0);
    }
    tableau[m][..n].copy_from_slice(c);

    let mut basis: Vec<usize> = (0..m).map(|i| n + i).collect();
    let eps = 1e-12;
    let max_pivots = 10_000usize;

    for _ in 0..max_pivots {
        // Bland's rule: smallest index with a negative reduced cost.
        let entering = (0..columns).find(|&j| tableau[m][j] < -eps);
        let Some(entering) = entering else {
            break;
        };

        let mut leaving = None;
        let mut best_ratio = f64::INFINITY;
        for i in 0..m {
            let coefficient = tableau[i][entering];
            if coefficient > eps {
                let ratio = tableau[i][columns] / coefficient;
                if ratio < best_ratio - eps
                    || ((ratio - best_ratio).abs() <= eps
                        && leaving.is_none_or(|row: usize| basis[i] < basis[row]))
                {
                    best_ratio = ratio;
                    leaving = Some(i);
                }
            }
        }
        let Some(leaving) = leaving else {
            return Err(OptError::Subproblem("LP is unbounded".into()));
        };

        let pivot = tableau[leaving][entering];
        for value in tableau[leaving].iter_mut() {
            *value /= pivot;
        }
        let pivot_row = tableau[leaving].clone();
        for (i, row) in tableau.iter_mut().enumerate() {
            if i == leaving {
                continue;
            }
            let factor = row[entering];
            if factor.abs() <= eps {
                continue;
            }
            for (value, pivot_value) in row.iter_mut().zip(pivot_row.iter()) {
                *value -= factor * pivot_value;
            }
        }
        basis[leaving] = entering;
    }

    let mut x = vec![0.0; n];
    for (i, &variable) in basis.iter().enumerate() {
        if variable < n {
            x[variable] = tableau[i][columns].max(0.0);
        }
    }
    if x.iter().any(|value| !value.is_finite()) {
        return Err(OptError::Subproblem("non-finite LP solution".into()));
    }
    Ok(x)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn simplex_solves_a_small_bounded_lp() {
        // min -x0 - 2 x1 subject to x0 + x1 <= 3, x0 <= 2, x1 <= 2.
        let c = [-1.0, -2.0];
        let a = vec![vec![1.0, 1.0], vec![1.0, 0.0], vec![0.0, 1.0]];
        let b = [3.0, 2.0, 2.0];
        let x = solve_lp(&c, &a, &b).unwrap();
        assert!((x[0] - 1.0).abs() < 1e-10);
        assert!((x[1] - 2.0).abs() < 1e-10);
    }

    #[test]
    fn options_defaults_match_the_manual() {
        let opts = OptOptions::default();
        assert!((opts.move_limit_fraction - 0.1).abs() < 1e-15);
    }
}
