//! `ccx-opt` — design sensitivity, optimisation and fatigue utilities.
//!
//! This crate is the numerical core of the CalculiX optimisation and fatigue
//! procedures.  It deliberately does not assemble finite-element matrices or
//! move meshes: the integration layer will compute the perturbed/adjoint
//! response fields and call the routines here.
//!
//! Public API
//! ----------
//!
//! * Design definitions — [`DesignVariable`], [`DesignKind`],
//!   [`DesignResponse`], [`ResponseKind`], [`DisplacementComponent`];
//! * response kernels — [`kreisselmeier_steinhauser`], [`displacement_norm`],
//!   [`total_mass`], [`von_mises`], [`principal_stresses`];
//! * sensitivities — [`finite_difference_sensitivity`],
//!   [`stress_sensitivity`], [`von_mises_sensitivity`];
//! * optimisation — [`optimize_slp`] with [`OptOptions`], [`OptResult`] and
//!   [`OptIteration`]; [`optimize_feasible_direction`] with
//!   [`FeasibleOptions`], [`FeasibleResult`] and [`FeasibleIteration`], and
//!   the `*FEASIBLE DIRECTION` primitives
//!   [`gradient_projection_direction`] / [`gradient_descent_direction`];
//! * response kernels — [`ks_response_and_gradient`],
//!   [`equivalent_plastic_strain_response`], [`eigenvalue_sensitivity`],
//!   [`eigenfrequency_sensitivity`], [`modal_stress_sensitivity`] and
//!   [`stress_measure_sensitivity`];
//! * sensitivity filtering — [`ExplicitFilter`], [`SymmetricMatrix`],
//!   [`forward_filter_implicit`], [`backward_filter_implicit`],
//!   [`mass_weighted_sensitivity`], [`SensitivityFrd`] and the `scalesen.f`
//!   helpers [`normalize_unit_length`] / [`normalize_max_absolute`];
//! * Green functions and adjoints — [`GreenSolver`], [`DenseLinearSolver`],
//!   [`GreenFunctions`], [`Receiver`], [`green_functions_from_solver`],
//!   [`dense_green_functions`], [`green_function_derivative`],
//!   [`green_receiver_derivative`], [`adjoint_solve`] and the analytic
//!   free-space kernels [`free_space_green`] /
//!   [`free_space_green_response`] (`greens.f`, `arpack.c`, `cloads.f`);
//! * material-orientation kinematics and `TYPE=ORIENTATION` sensitivities —
//!   [`orientation_matrix`], [`rotation_vector`], [`rotation_matrix`],
//!   [`perturb_orientation`], [`stress_transform`], [`rotate_stress`],
//!   [`elastic_tensor`], [`elastic_tensor_orientation_derivative`],
//!   [`elastic_tensor_orientation_gradient`],
//!   [`stress_orientation_derivative`],
//!   [`orientation_finite_difference_sensitivity`],
//!   [`orientation_forward_difference_sensitivity`] (`transformatrix.f`,
//!   `rotationvector.f`, `rotationvectorinv.f`, `sensi_orien.c`,
//!   `objectivemain_se.c`);
//! * fatigue — [`FatigueMethod`], [`fatigue_life`], [`basquin_coefficients`],
//!   [`miner_damage`], [`miner_life`], [`rainflow`];
//! * [`OptError`] for all invalid-input and non-convergence reports.
//!
//! Original sources followed
//! -------------------------
//!
//! * `src/objectives.f`, `src/constraint.f`, `src/feasibledirection.c` and the
//!   `*DESIGN VARIABLES`, `*DESIGN RESPONSE`, `*CONSTRAINT`, `*OBJECTIVE`
//!   sections of `doc/CalculiX.tex` — design-variable and design-response
//!   definitions, KS approximation, LE/GE constraints, linearised feasible
//!   directions and move limits.
//! * `src/objective_disp*.f`, `src/objective_stress*.f`,
//!   `src/objective_mass_dx.f`, `src/objective_shapeener_tot.f`,
//!   `src/objective_freq.f`, `src/objective_peeq.f`, `src/calcstress.f` —
//!   response functions and their derivatives.
//! * `src/stress_sen_dx.c`, `src/stress_sen_dv.c`,
//!   `src/objective_stress_dx_dy.f` — stress sensitivities by the chain rule.
//! * `src/sensitivitys.f`, `src/clonesensitivities.f` — sensitivity-step
//!   bookkeeping (objective first, duplicated responses).
//! * `src/hcfs.f`, `src/combilcfhcf.f`, `src/attach_1d_cracklength.f` and the
//!   "Crack propagation" / `*HCF` sections of `doc/CalculiX.tex` — LCF/HCF
//!   terminology and the Paris-law context.  CalculiX has no Basquin/Miner/
//!   rainflow implementation; those follow the standard ASTM E1049-85 /
//!   Palmgren-Miner definitions documented in [`fatigue`].
//! * `src/checkconstraint.f`, `src/nmatrix.f`, `src/preprojectgrad.f`,
//!   `src/projectgrad.f`, `src/checkprojectgrad.f`,
//!   `src/calcfeasibledirection_gp.f`, `src/calcfeasibledirection_gd.f` and
//!   `src/writeinputdeck2.f` — the gradient-projection active set, its
//!   multiplier sign rules and the design-variable update
//!   ([`feasible`]).
//! * `src/frd_sen.c`, `src/scalesen.f`, `src/filterforwardmain.c`,
//!   `src/filterforward_exp.f`, `src/filterforward_imp.f`,
//!   `src/mafillfilter.f`, `src/mafillmm.f`, `src/prefilter.f` — the
//!   `DFDN`/`DFDNFIL` output convention and the explicit/implicit forward
//!   filters ([`filter`]).
//! * `src/objective_stress_dx_dy.f`, `src/objective_stress_se.f`,
//!   `src/objective_modalstress.f`, `src/objective_peeq.f`,
//!   `src/peeq_sen_dx.c`, `src/objective_freq.f` — response gradients,
//!   modal stress and the eigenvalue derivative ([`responses`]).
//! * `src/greens.f`, `src/cloads.f` (`OMEGA0=`), `src/arpack.c`
//!   (`igreen == 1`), `src/objectivemain_se.c` (`GREEN` branch) and the
//!   "Green functions" section of `doc/CalculiX.tex` — free-space and
//!   discrete Green functions, receiver responses and adjoint derivatives
//!   ([`green`]).
//! * `src/transformatrix.f`, `src/rotationvector.f`,
//!   `src/rotationvectorinv.f`, `src/sensi_orien.c`, `src/orthotropic.f`,
//!   `src/linel.f` and the orientation branch of `src/objectivemain_se.c` —
//!   orientation-vector perturbations (`Rx`, `Ry`, `Rz`), rotated elasticity
//!   tensors, stress rotation and analytic/finite-difference orientation
//!   sensitivities ([`orientation`]).
//!
//! Conventions
//! -----------
//!
//! * Stress tensors are ordered `[sxx, syy, szz, sxy, syz, szx]`, as in
//!   `calcstress.f`.
//! * Design responses used as constraints in [`optimize_slp`] are
//!   inequalities `g(x) <= 0`; a CalculiX `GE` constraint must be negated by
//!   the caller.  The feasible-direction API also carries the original
//!   [`ConstraintSense`] so that `GE` constraints keep their Fortran
//!   multiplier sign rule.
//! * All indices are 0-based, as everywhere in the Rust port.

#![forbid(unsafe_code)]

pub mod design;
pub mod error;
pub mod fatigue;
pub mod feasible;
pub mod filter;
pub mod green;
pub mod orientation;
pub mod responses;
pub mod sensitivity;
pub mod slp;

pub use design::{
    DesignKind, DesignResponse, DesignVariable, DisplacementComponent, ResponseKind,
    displacement_norm, kreisselmeier_steinhauser, total_mass,
};
pub use error::OptError;
pub use fatigue::{
    FatigueMethod, basquin_coefficients, fatigue_life, miner_damage, miner_life, rainflow,
};
pub use feasible::{
    ConstraintGradient, ConstraintSense, FeasibleConstraint, FeasibleDirection, FeasibleIteration,
    FeasibleOptions, FeasibleResult, gradient_descent_direction, gradient_projection_direction,
    normalized_constraint_value, optimize_feasible_direction,
};
pub use filter::{
    ExplicitFilter, SensitivityFrd, SymmetricMatrix, backward_filter_implicit,
    flip_for_minimization, forward_filter_implicit, mass_weighted_sensitivity,
    normalize_max_absolute, normalize_unit_length,
};
pub use green::{
    DenseLinearSolver, GreenFunctions, GreenSolver, MediumDimension, Receiver, adjoint_solve,
    dense_green_functions, free_space_green, free_space_green_response, green_function_derivative,
    green_functions_from_solver, green_receiver_derivative,
};
pub use orientation::{
    ORIENTATION_PERTURBATION, elastic_tensor, elastic_tensor_orientation_derivative,
    elastic_tensor_orientation_gradient, elastic_tensor_orientation_gradient_fd,
    orientation_components, orientation_finite_difference_sensitivity,
    orientation_forward_difference_sensitivity, orientation_matrix, orientation_matrix_derivative,
    perturb_orientation, rotate_strain, rotate_stress, rotated_stress_derivative, rotation_matrix,
    rotation_vector, strain_to_local, strain_transform, stress_orientation_derivative,
    stress_orientation_gradient, stress_to_local, stress_transform,
};
pub use responses::{
    KsResponse, ModalStressSensitivity, eigenfrequency_sensitivity, eigenvalue_sensitivity,
    equivalent_plastic_strain_response, ks_response_and_gradient, ks_stress_response,
    modal_stress_sensitivity, stress_measure_sensitivity,
};
pub use sensitivity::{
    finite_difference_sensitivity, principal_stresses, stress_sensitivity, von_mises,
    von_mises_sensitivity,
};
pub use slp::{OptIteration, OptOptions, OptResult, optimize_slp};
