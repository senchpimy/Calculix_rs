//! Nonlinear solution procedures for the CalculiX Rust port.
//!
//! This crate ports the *iteration driver* of CalculiX, not its element
//! assembly.  It provides a dependency-free Newton–Raphson solver with the
//! convergence criteria and line search of `src/checkconvergence.c` and
//! `src/nonlingeo.c`, plus topology-free adapters that a later integration
//! layer can fill with an assembled stiffness, constitutive updates and
//! contact contributions.
//!
//! # Residual and tangent convention
//!
//! A system is defined by
//!
//! ```text
//! r(u) = f_int(u) - f_ext = 0,      J(u) = dr/du.
//! ```
//!
//! Each Newton iteration solves `J du = -r` and applies `u += lambda du`.
//! CalculiX stores the opposite residual (`b = f_ext - f_int`) and solves the
//! same equation with both sides negated; see [`solve`] for the details.
//!
//! # Convergence criteria (source: `checkconvergence.c`)
//!
//! With `r_max = ||r||_inf`, `c_max = ||u_k - u_{k-1}||_inf` and
//! `u_max = ||u_k - u_0||_inf`, convergence requires the force criterion
//!
//! ```text
//! r_max <= c_1 * q_ref
//! ```
//!
//! **and** at least one of the solution criteria
//!
//! ```text
//! c_max <= c_2 * u_max        (1 % in CalculiX: C_n = 0.02)
//! c_max < 1e-8                (literal `cam[0] < 1.e-8`)
//! ```
//!
//! CalculiX also accepts an estimated-correction criterion
//! (`r_i c_i / min(r_{i-1}, r_{i-2}) < c_2 u_max`) and a "linear increment"
//! test (`r_max <= R_l q_ref`, `R_l = 1e-8`).  The latter is the role of
//! [`NewtonOptions::tol_rel`] here, which scales the initial residual as the
//! reference force `q_ref`.  The estimate-based alternative is not reproduced
//! because it requires two previous residuals; this is documented as a
//! deviation.
//!
//! # Line search (source: `nonlingeo.c`, `doc/CalculiX.tex`)
//!
//! ```text
//! lambda = (du . r_old) / (du . r_old - du . r_new),   lambda in [0.25, 1.01]
//! ```
//!
//! The original applies it to static face-to-face penalty contact only; this
//! crate enables it by default for every system (disable with
//! [`NewtonOptions::line_search`]).
//!
//! # Modules
//!
//! * [`solve`], [`solve_modified`] — full and modified Newton;
//! * [`StructuralProblem`] — `K u + f_material + f_contact - f_ext`;
//! * [`solve_arc_length`] — optional Riks continuation (not present in the
//!   original sources; see [`arc_length`]).
//!
//! # Deliberate deviations
//!
//! * CalculiX requires at least two iterations (`iit > 1`) before declaring
//!   convergence; this driver accepts a single (or zero) iteration.
//! * The reference force is the initial residual norm instead of the
//!   increment-averaged force `qam`; without an increment history there is no
//!   previous average to use.
//! * The line search is available for all systems, not only contact.
//! * The dense partial-pivot solve replaces SPOOLES/PARDISO.
//! * [`StructuralProblem`] applies the constitutive law per degree of freedom
//!   as a uniaxial material point; a real element assembly should implement
//!   [`NonlinearSystem`] directly.
//! * Arc-length continuation has no counterpart in `../src`.

#![forbid(unsafe_code)]

mod arc_length;
mod error;
mod linalg;
mod newton;
mod structural;

pub use arc_length::{
    ArcLengthOptions, ArcLengthResult, ArcLengthStep, ParametricSystem, solve_arc_length,
};
pub use error::NlError;
pub use newton::{
    ConvergenceEntry, NewtonOptions, NewtonResult, NonlinearSystem, solve, solve_modified,
};
pub use structural::{ContactContribution, MaterialPoint, StructuralProblem};

#[cfg(test)]
mod tests {
    use super::*;

    /// `r(u) = u^2 - 2`, `J = 2 u`.
    struct Square;

    impl NonlinearSystem for Square {
        fn len(&self) -> usize {
            1
        }

        fn residual(&mut self, u: &[f64]) -> Result<Vec<f64>, NlError> {
            Ok(vec![u[0] * u[0] - 2.0])
        }

        fn tangent(&mut self, u: &[f64]) -> Result<Vec<f64>, NlError> {
            Ok(vec![2.0 * u[0]])
        }
    }

    #[test]
    fn default_options_match_the_contract() {
        let opts = NewtonOptions::default();
        assert_eq!(opts.max_iter, 50);
        assert!((opts.tol_abs - 1.0e-10).abs() < f64::EPSILON);
        assert!((opts.tol_rel - 1.0e-8).abs() < f64::EPSILON);
        assert!(opts.line_search);
        assert!(!opts.modified);
    }

    #[test]
    fn scalar_square_root_converges() {
        let result = solve(&mut Square, &[1.0], &NewtonOptions::default()).unwrap();
        assert!(result.converged);
        assert!((result.u[0] - std::f64::consts::SQRT_2).abs() < 1.0e-12);
    }

    #[test]
    fn empty_system_is_trivially_converged() {
        struct Empty;
        impl NonlinearSystem for Empty {
            fn len(&self) -> usize {
                0
            }
            fn residual(&mut self, _: &[f64]) -> Result<Vec<f64>, NlError> {
                Ok(Vec::new())
            }
            fn tangent(&mut self, _: &[f64]) -> Result<Vec<f64>, NlError> {
                Ok(Vec::new())
            }
        }
        let result = solve(&mut Empty, &[], &NewtonOptions::default()).unwrap();
        assert_eq!(result.iterations, 0);
        assert!(result.converged);
    }
}
