//! Cyclic symmetry handling for the CalculiX Rust port.
//!
//! # What this crate does
//!
//! A cyclic symmetric structure consists of `N` identical sectors arranged
//! around an axis. Under cyclic symmetric loading the displacements of the
//! datum sector obey
//!
//! ```text
//! u_right = R u_left,        R = R(2*pi/N, axis)          (1)
//! ```
//!
//! in *cylindrical* coordinates (i.e. `R` is a physical rotation, not the
//! identity — `doc/CalculiX.tex:12671`: "the right boundary of the sector
//! exhibits the same displacements as the left boundary, in cylindrical
//! coordinates (NOT in rectangular coordinates!)"). This crate
//!
//! 1. pairs the nodes of the two sides of the datum sector
//!    ([`build_map`]),
//! 2. turns each pair into three (six with rotations) linear multi-point
//!    constraints `u_right - R u_left = 0` ([`cyclic_equations`]), and
//! 3. expands the datum sector to the complete revolution for output
//!    ([`expand_to_full`], [`expand_displacements`]).
//!
//! # Source of the formulation
//!
//! * `src/cyclicsymmetrymodels.f` — reads `*CYCLIC SYMMETRY MODEL`, builds the
//!   radial/axial `(r, z)` data field of the independent side (`rcs`, `zcs`,
//!   `ics`), determines the sector angle from the geometry and checks it
//!   against `360/NPHYS` with a 1 % tolerance (lines 645-917), detects nodes on
//!   the axis (lines 743-747), and calls the MPC generator for every dependent
//!   node (lines 1279-1388). Rotations of the sector for the `CONTACT` branch
//!   use the Rodrigues matrix built at lines 1132-1157.
//! * `src/generatecycmpcs.f` — generates the coupling: for `ndir = 1..3` it
//!   writes `sum_n al(n,ndir) u_dep,n - sum_n ar(n,ndir) u_ind,n = 0` where
//!   `al`/`ar` are the cylindrical transformation matrices of the dependent
//!   and independent node (lines 212-312), plus a temperature MPC with
//!   coefficients `+1/-1` (lines 314-383) and pressure/turbulence MPCs with the
//!   same structure (lines 385-467).
//! * `src/transformatrix.f` — the cylindrical local frame at a point
//!   (radial, tangential, axial), with the special case of points on the axis.
//! * `src/near2d.f` — nearest node in the `(r, z)` plane, used by CalculiX for
//!   the pairing.
//! * `doc/CalculiX.tex` §*CYCLIC SYMMETRY MODEL* (line 21596) and the static /
//!   frequency analysis chapters (lines 12671, 12734, 12774).
//!
//! ## Equivalence of the two forms of the coupling
//!
//! With the local frames `A_dep`, `A_ind` (columns = local basis vectors in
//! global coordinates) the Fortran rows say "the local components are equal",
//! `A_dep^T u_dep = A_ind^T u_ind`. Since the two nodes of a pair differ by
//! the sector rotation, `A_dep = R A_ind`, hence
//! `u_dep = R^T u_ind`, i.e. `u_ind = R u_dep`. Writing `dep = left` and
//! `ind = right` (the naming of `test/greencyc1.inp`, `*TIE` line
//! `left,right`, left = slave = dependent) this is exactly equation (1).
//! CalculiX eliminates the *left* dof (`al` appears in the first, slave term);
//! [`cyclic_equations`] emits the algebraically identical equation with the
//! *right* node as dependent, which is the `u_right = R u_left` form required
//! by the wave 5 contract. The solution of the constrained system is the same;
//! only which of the two duplicated seam dofs is kept differs.
//!
//! # Not implemented (on purpose)
//!
//! * Non-matching meshes: CalculiX triangulates the master surface and
//!   interpolates (`linkdissimilar`). The port requires one-to-one node pairs
//!   and reports everything else through [`CyclicMap::unmatched_left`] /
//!   [`CyclicMap::unmatched_right`].
//! * Complex phase shifts (`*SELECT CYCLIC SYMMETRY MODES`, nodal diameters
//!   `> 0`). The generated constraints are always the nodal-diameter-0 ones
//!   (`src/generatecycmpcs.f:208-211`).
//! * Non-linear `CONTACT` on the cyclic boundary, and `MULTISTAGE` /
//!   superelement (`MATRIX=`) variants.
//!
//! # Example
//!
//! ```
//! use ccx_cyclic::{CyclicOptions, CyclicSides, build_map, cyclic_equations, expand_to_full};
//!
//! // Quarter of a ring around the z axis: left at 0°, right at 90°.
//! let coords = [
//!     [2.0, 0.0, 0.0], // 0: left,  r = 2
//!     [1.0, 0.0, 0.0], // 1: left,  r = 1
//!     [0.0, 2.0, 0.0], // 2: right, r = 2
//!     [0.0, 1.0, 0.0], // 3: right, r = 1
//!     [0.0, 0.0, 3.0], // 4: on the axis
//! ];
//! let sides = CyclicSides::new(vec![0, 1, 4], vec![2, 3, 4]);
//! let opts = CyclicOptions::new(4, [0.0; 3], [0.0, 0.0, 1.0], 1e-8);
//!
//! let map = build_map(&coords, &sides, &opts)?;
//! assert_eq!(map.pairs, vec![(0, 2), (1, 3)]); // node 4 is on the axis
//! assert!(map.is_complete());
//!
//! let equations = cyclic_equations(&map, 3, 1e-12)?;
//! assert_eq!(equations.len(), 6); // 2 pairs × 3 translations
//!
//! // Radial expansion, a cyclic field: u = 0.1 * (x, y, z).
//! let u: Vec<[f64; 3]> = coords.iter().map(|x| [0.1 * x[0], 0.1 * x[1], 0.1 * x[2]]).collect();
//! let (full_x, full_u) = expand_to_full(&coords, &u, &opts)?;
//! assert_eq!(full_x.len(), 4 * 5);
//! # Ok::<(), ccx_cyclic::CyclicError>(())
//! ```

#![forbid(unsafe_code)]

mod equations;
mod expand;
mod geometry;
mod map;
mod types;

pub use equations::{cyclic_equations, cyclic_equations_with_diameter};
pub use expand::{ExpandedNode, ExpandedSector, expand_displacements, expand_to_full};
pub use map::build_map;
pub use types::{CyclicError, CyclicMap, CyclicOptions, CyclicSides};
