//! Sensitivity filtering and the `DFDN`/`DFDNFIL` FRD output pair.
//!
//! Original sources followed
//! -------------------------
//!
//! * `src/frd_sen.c` — every `SEN*` (and `FEASDIR`) block contains two
//!   components: `DFDN`, the derivative w.r.t. the control field `s`, and
//!   `DFDNFIL`, the filtered/normalised derivative.
//! * `src/scalesen.f` — the four scaling modes:
//!   1. unit Euclidean length,
//!   2. largest absolute value one,
//!   3. sign flip of an objective for minimisation,
//!   4. largest absolute value of the final feasible direction one.
//! * `src/filterforwardmain.c`, `src/filterforward_exp.f`,
//!   `src/mafillfilter.f`, `src/mafillmm.f` — explicit forward filter
//!   `A = V⁻¹ W M` (mass matrix `M`, cone weight matrix `W`, row
//!   normalisation `V`).
//! * `src/filterforward_imp.f` — implicit forward filter, which solves
//!   `(r² K + M) y = M b`, with `K` the derivative of the mass matrix.
//! * `src/filterbackwardmain.c`, `src/filterbackward_exp.f`,
//!   `src/filterbackward_imp.f` — backward filtering of design-response
//!   sensitivities in a `*SENSITIVITY` step: explicit `W V⁻¹ b`
//!   ([`ExplicitFilter::apply_backward`]) and implicit
//!   `(r² K + M) y = b` ([`backward_filter_implicit`]).  The Fortran comments
//!   name the explicit operator `A^T = M W V⁻¹`; `filterbackward_exp.f` only
//!   performs `W V⁻¹` (the mass multiplication is provided separately as
//!   [`ExplicitFilter::apply_transpose`]).  The no-filter branch solves
//!   `M y = b` ([`mass_weighted_sensitivity`]).
//! * `src/prefilter.f` — filter radius from the `*FILTER` data line.
//!
//! The `.frd` convention reproduced here is:
//!
//! * a `*SENSITIVITY` step prints the raw derivative in `DFDN` and its
//!   unit-length scaled copy in `DFDNFIL` (`scalesen.f`, flag 1);
//! * a `*FEASIBLE DIRECTION` step prints the projected gradient (largest
//!   component one) in `DFDN` and the forward-filtered direction (again
//!   largest component one) in `DFDNFIL` (flags 3/4).
//!
//! The finite-element integration layer assembles the mass matrix and its
//! derivative; this crate only performs the matrix operations, so the same
//! routines can be used with any mesh representation.

use crate::error::OptError;

/// A real symmetric matrix in diagonal + upper-triangular triplet form.
#[derive(Debug, Clone, PartialEq)]
pub struct SymmetricMatrix {
    /// Main diagonal.
    pub diagonal: Vec<f64>,
    /// Upper-triangular entries `(row, column, value)` with `row < column`.
    pub upper: Vec<(usize, usize, f64)>,
}

impl SymmetricMatrix {
    /// Creates a diagonal matrix.
    pub fn diagonal(diagonal: Vec<f64>) -> Result<Self, OptError> {
        if diagonal.is_empty() {
            return Err(OptError::Empty("symmetric matrix"));
        }
        if diagonal.iter().any(|value| !value.is_finite()) {
            return Err(OptError::NonFinite("symmetric matrix"));
        }
        Ok(Self {
            diagonal,
            upper: Vec::new(),
        })
    }

    /// Number of rows/columns.
    pub fn size(&self) -> usize {
        self.diagonal.len()
    }

    /// Adds an upper-triangular entry, accumulating duplicates.
    pub fn add_upper(&mut self, row: usize, column: usize, value: f64) -> Result<(), OptError> {
        if row >= self.size() || column >= self.size() {
            return Err(OptError::DimensionMismatch {
                context: "symmetric matrix entry",
                expected: self.size(),
                got: row.max(column) + 1,
            });
        }
        if !value.is_finite() {
            return Err(OptError::NonFinite("symmetric matrix entry"));
        }
        if row == column {
            self.diagonal[row] += value;
            return Ok(());
        }
        let (row, column) = if row < column {
            (row, column)
        } else {
            (column, row)
        };
        if let Some(entry) = self
            .upper
            .iter_mut()
            .find(|(i, j, _)| *i == row && *j == column)
        {
            entry.2 += value;
            return Ok(());
        }
        self.upper.push((row, column, value));
        Ok(())
    }

    /// Matrix-vector product `A x`.
    pub fn multiply(&self, x: &[f64]) -> Result<Vec<f64>, OptError> {
        if x.len() != self.size() {
            return Err(OptError::DimensionMismatch {
                context: "symmetric matrix product",
                expected: self.size(),
                got: x.len(),
            });
        }
        let mut result: Vec<f64> = self
            .diagonal
            .iter()
            .zip(x.iter())
            .map(|(diagonal, value)| diagonal * value)
            .collect();
        for &(row, column, value) in &self.upper {
            result[row] += value * x[column];
            result[column] += value * x[row];
        }
        Ok(result)
    }

    /// Expands the matrix into a dense row-major `n x n` array.
    pub fn to_dense(&self) -> Vec<Vec<f64>> {
        let n = self.size();
        let mut dense = vec![vec![0.0; n]; n];
        for (index, value) in self.diagonal.iter().enumerate() {
            dense[index][index] = *value;
        }
        for &(row, column, value) in &self.upper {
            dense[row][column] = value;
            dense[column][row] = value;
        }
        dense
    }
}

/// Scales a vector to unit Euclidean length (`scalesen.f`, `iscaleflag=1`).
///
/// An all-zero vector is returned unchanged (the Fortran routine would divide
/// by zero; a zero sensitivity has no direction and is more usefully kept at
/// zero).
pub fn normalize_unit_length(values: &[f64]) -> Result<Vec<f64>, OptError> {
    validate_vector(values, "sensitivity vector")?;
    let norm = values.iter().map(|value| value * value).sum::<f64>().sqrt();
    if norm == 0.0 {
        return Ok(values.to_vec());
    }
    Ok(values.iter().map(|value| value / norm).collect())
}

/// Scales a vector so that its largest absolute component is one
/// (`scalesen.f`, `iscaleflag=2`/`4`).
pub fn normalize_max_absolute(values: &[f64]) -> Result<Vec<f64>, OptError> {
    validate_vector(values, "sensitivity vector")?;
    let max_abs = values
        .iter()
        .copied()
        .fold(0.0_f64, |acc, value| acc.max(value.abs()));
    if max_abs == 0.0 {
        return Ok(values.to_vec());
    }
    Ok(values.iter().map(|value| value / max_abs).collect())
}

/// `scalesen.f`, `iscaleflag=3`: flips the sign of a minimisation objective.
pub fn flip_for_minimization(values: &mut [f64], minimize: bool) {
    if minimize {
        for value in values {
            *value = -*value;
        }
    }
}

fn validate_vector(values: &[f64], what: &'static str) -> Result<(), OptError> {
    if values.is_empty() {
        return Err(OptError::Empty(what));
    }
    if values.iter().any(|value| !value.is_finite()) {
        return Err(OptError::NonFinite(what));
    }
    Ok(())
}

/// Explicit forward filter `V⁻¹ W M` (`filterforward_exp.f`).
///
/// * `mass` is the surface mass matrix of `mafillmm.f`;
/// * `filter` holds the cone weights `W` (diagonal one, off-diagonal
///   `max(0, (r - d)/r)` optionally multiplied by the direction-weighting
///   scalar) and the row normalisation `V`;
/// * `raw` is the unfiltered sensitivity.
///
/// The three steps of `filterforward_exp.f` are performed in order:
/// `t = M b`, then `y = W t`, then `y /= V`.
#[derive(Debug, Clone, PartialEq)]
pub struct ExplicitFilter {
    /// Cone weight matrix `W` (diagonal entries are one).
    pub weights: SymmetricMatrix,
    /// Row normalisation `V`.
    pub weighting: Vec<f64>,
}

impl ExplicitFilter {
    /// Builds the explicit filter from nodal coordinates.
    ///
    /// `design_nodes` are indices into `coordinates`; `normals` are the unit
    /// design directions (`xdesi`).  The linear cone
    /// `filterval = max(0, (r - |x_i - x_j|)/r)` and the optional direction
    /// weighting `max(0, n_i · n_j)` of `mafillfilter.f` are used.  `areas`
    /// defaults to one per design variable (the surface-area weights of
    /// `mafillmm.f` can be supplied by the caller).
    pub fn from_design_nodes(
        coordinates: &[[f64; 3]],
        design_nodes: &[usize],
        normals: &[[f64; 3]],
        radius: f64,
        direction_weighting: bool,
        areas: Option<&[f64]>,
    ) -> Result<Self, OptError> {
        let n = design_nodes.len();
        if n == 0 {
            return Err(OptError::Empty("design variables"));
        }
        if normals.len() != n {
            return Err(OptError::DimensionMismatch {
                context: "filter normals",
                expected: n,
                got: normals.len(),
            });
        }
        if let Some(areas) = areas
            && areas.len() != n
        {
            return Err(OptError::DimensionMismatch {
                context: "filter areas",
                expected: n,
                got: areas.len(),
            });
        }
        if !radius.is_finite() || radius <= 0.0 {
            return Err(OptError::Message(
                "filter radius must be finite and positive".into(),
            ));
        }
        let area = |index: usize| areas.map_or(1.0, |values| values[index]);
        // `mafillfilter.f` normalises the direction dot product by the squared
        // length of the first design direction (`distmin`).
        let distmin = normals[0]
            .iter()
            .map(|value| value * value)
            .sum::<f64>()
            .sqrt();
        let distmin_squared = if distmin > 0.0 {
            distmin * distmin
        } else {
            1.0
        };
        let mut weights = SymmetricMatrix::diagonal(vec![1.0; n])?;
        let mut weighting = Vec::with_capacity(n);
        for (index, &node) in design_nodes.iter().enumerate() {
            let first = *coordinates.get(node).ok_or(OptError::DimensionMismatch {
                context: "filter coordinate",
                expected: coordinates.len(),
                got: node + 1,
            })?;
            let mut row = area(index);
            for (other, &other_node) in design_nodes.iter().enumerate() {
                if other == index {
                    continue;
                }
                let second = *coordinates
                    .get(other_node)
                    .ok_or(OptError::DimensionMismatch {
                        context: "filter coordinate",
                        expected: coordinates.len(),
                        got: other_node + 1,
                    })?;
                let dx = first[0] - second[0];
                let dy = first[1] - second[1];
                let dz = first[2] - second[2];
                let distance = (dx * dx + dy * dy + dz * dz).sqrt();
                let cone = ((radius - distance) / radius).max(0.0);
                if cone == 0.0 {
                    continue;
                }
                let scalar = if direction_weighting {
                    let dot = normals[index][0] * normals[other][0]
                        + normals[index][1] * normals[other][1]
                        + normals[index][2] * normals[other][2];
                    (dot / distmin_squared).max(0.0)
                } else {
                    1.0
                };
                if scalar == 0.0 {
                    continue;
                }
                // Every unordered pair is visited from both directions; add
                // the entry once (the row sum below already sees both).
                if other > index {
                    weights.add_upper(index, other, cone * scalar)?;
                }
                row += area(other) * cone;
            }
            weighting.push(row);
        }
        Ok(Self { weights, weighting })
    }

    /// Applies `V⁻¹ W M` to `raw` (explicit forward filter of
    /// `filterforward_exp.f`).
    pub fn apply(&self, mass: &SymmetricMatrix, raw: &[f64]) -> Result<Vec<f64>, OptError> {
        if mass.size() != self.weights.size() || raw.len() != mass.size() {
            return Err(OptError::DimensionMismatch {
                context: "explicit filter",
                expected: mass.size(),
                got: raw.len(),
            });
        }
        let weighted = mass.multiply(raw)?;
        let mut filtered = self.weights.multiply(&weighted)?;
        for (value, normalisation) in filtered.iter_mut().zip(self.weighting.iter()) {
            if *normalisation == 0.0 {
                return Err(OptError::Message(
                    "zero explicit-filter normalisation".into(),
                ));
            }
            *value /= normalisation;
        }
        Ok(filtered)
    }

    /// Applies the explicit backward filter `W V⁻¹ raw` of
    /// `filterbackward_exp.f`.
    ///
    /// The Fortran comment writes the adjoint operator as `A^T = M W V⁻¹`,
    /// but the routine itself performs only the `V⁻¹` and `W` multiplications
    /// on the sensitivities; [`Self::apply_transpose`] includes the mass
    /// matrix multiplication for callers that need the algebraic transpose.
    pub fn apply_backward(&self, raw: &[f64]) -> Result<Vec<f64>, OptError> {
        let n = self.weights.size();
        if raw.len() != n {
            return Err(OptError::DimensionMismatch {
                context: "backward explicit filter",
                expected: n,
                got: raw.len(),
            });
        }
        if raw.iter().any(|value| !value.is_finite()) {
            return Err(OptError::NonFinite("sensitivity vector"));
        }
        let mut scaled = Vec::with_capacity(n);
        for (&value, &normalisation) in raw.iter().zip(self.weighting.iter()) {
            if normalisation == 0.0 {
                return Err(OptError::Message(
                    "zero explicit-filter normalisation".into(),
                ));
            }
            scaled.push(value / normalisation);
        }
        self.weights.multiply(&scaled)
    }

    /// Applies the algebraic transpose `M W V⁻¹` of the explicit filter to
    /// `raw`.
    pub fn apply_transpose(
        &self,
        mass: &SymmetricMatrix,
        raw: &[f64],
    ) -> Result<Vec<f64>, OptError> {
        if mass.size() != self.weights.size() {
            return Err(OptError::DimensionMismatch {
                context: "backward explicit filter mass matrix",
                expected: self.weights.size(),
                got: mass.size(),
            });
        }
        let weighted = self.apply_backward(raw)?;
        mass.multiply(&weighted)
    }
}

/// Assembles the symmetric implicit-filter matrix `r² K + M`.
fn implicit_filter_system(
    mass: &SymmetricMatrix,
    mass_derivative: &SymmetricMatrix,
    radius: f64,
) -> Result<SymmetricMatrix, OptError> {
    if mass.size() != mass_derivative.size() {
        return Err(OptError::DimensionMismatch {
            context: "implicit filter",
            expected: mass.size(),
            got: mass_derivative.size(),
        });
    }
    if !radius.is_finite() || radius <= 0.0 {
        return Err(OptError::Message(
            "filter radius must be finite and positive".into(),
        ));
    }
    let mut system = mass_derivative.clone();
    let factor = radius * radius;
    for value in &mut system.diagonal {
        *value *= factor;
    }
    for entry in &mut system.upper {
        entry.2 *= factor;
    }
    for (value, mass_value) in system.diagonal.iter_mut().zip(mass.diagonal.iter()) {
        *value += mass_value;
    }
    for (row, column, value) in &mass.upper {
        system.add_upper(*row, *column, *value)?;
    }
    Ok(system)
}

/// Implicit forward filter `(r² K + M) y = M b` (`filterforward_imp.f`).
///
/// `mass` is the mass matrix `M`, `mass_derivative` its derivative `K`, and
/// `radius` the filter radius from the `*FILTER` data line.  The linear
/// system is solved densely; the integration layer may substitute its own
/// sparse solver for large models.
pub fn forward_filter_implicit(
    raw: &[f64],
    mass: &SymmetricMatrix,
    mass_derivative: &SymmetricMatrix,
    radius: f64,
) -> Result<Vec<f64>, OptError> {
    if mass.size() != mass_derivative.size() || raw.len() != mass.size() {
        return Err(OptError::DimensionMismatch {
            context: "implicit filter",
            expected: mass.size(),
            got: raw.len(),
        });
    }
    if !radius.is_finite() || radius <= 0.0 {
        return Err(OptError::Message(
            "filter radius must be finite and positive".into(),
        ));
    }
    let rhs = mass.multiply(raw)?;
    let system = implicit_filter_system(mass, mass_derivative, radius)?;
    solve_dense(&system.to_dense(), &rhs)
}

/// Implicit backward filter `(r² K + M) y = raw`
/// (`filterbackwardmain.c` / `filterbackward_imp.f`).
///
/// Unlike [`forward_filter_implicit`], the right-hand side is the raw
/// sensitivity itself (the Fortran `filterbackwardmain.c` branch solves the
/// assembled `r² K + M` system for each response).
pub fn backward_filter_implicit(
    raw: &[f64],
    mass: &SymmetricMatrix,
    mass_derivative: &SymmetricMatrix,
    radius: f64,
) -> Result<Vec<f64>, OptError> {
    if mass.size() != mass_derivative.size() || raw.len() != mass.size() {
        return Err(OptError::DimensionMismatch {
            context: "backward implicit filter",
            expected: mass.size(),
            got: raw.len(),
        });
    }
    if raw.iter().any(|value| !value.is_finite()) {
        return Err(OptError::NonFinite("sensitivity vector"));
    }
    let system = implicit_filter_system(mass, mass_derivative, radius)?;
    solve_dense(&system.to_dense(), raw)
}

/// No-filter branch of `filterbackwardmain.c`: solves `M y = raw` for the
/// sensitivities ("scaling of sensitivities with mass matrix").
pub fn mass_weighted_sensitivity(
    raw: &[f64],
    mass: &SymmetricMatrix,
) -> Result<Vec<f64>, OptError> {
    if raw.len() != mass.size() {
        return Err(OptError::DimensionMismatch {
            context: "mass-scaled sensitivity",
            expected: mass.size(),
            got: raw.len(),
        });
    }
    if raw.iter().any(|value| !value.is_finite()) {
        return Err(OptError::NonFinite("sensitivity vector"));
    }
    solve_dense(&mass.to_dense(), raw)
}

/// Dense Gaussian elimination with partial pivoting.
fn solve_dense(matrix: &[Vec<f64>], rhs: &[f64]) -> Result<Vec<f64>, OptError> {
    let n = rhs.len();
    if matrix.len() != n || matrix.iter().any(|row| row.len() != n) {
        return Err(OptError::Message(
            "implicit-filter system is not square".into(),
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
            return Err(OptError::Message("singular implicit-filter system".into()));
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

/// The two FRD components of a sensitivity block (`frd_sen.c`).
#[derive(Debug, Clone, PartialEq)]
pub struct SensitivityFrd {
    /// Raw derivative (`DFDN`).
    pub dfdn: Vec<f64>,
    /// Filtered/normalised derivative (`DFDNFIL`).
    pub dfdnfil: Vec<f64>,
}

impl SensitivityFrd {
    /// `*SENSITIVITY` step without a filter: the raw derivative and its
    /// unit-length copy.
    pub fn from_raw(raw: &[f64]) -> Result<Self, OptError> {
        Ok(Self {
            dfdn: raw.to_vec(),
            dfdnfil: normalize_unit_length(raw)?,
        })
    }

    /// `*SENSITIVITY` step with a backward filter (`filterbackwardmain.c`):
    /// `DFDN` is the unfiltered derivative and `DFDNFIL` the unit-length
    /// copy of the filtered derivative.
    pub fn from_filtered(raw: &[f64], filtered_raw: &[f64]) -> Result<Self, OptError> {
        if raw.len() != filtered_raw.len() {
            return Err(OptError::DimensionMismatch {
                context: "filtered sensitivity pair",
                expected: raw.len(),
                got: filtered_raw.len(),
            });
        }
        Ok(Self {
            dfdn: raw.to_vec(),
            dfdnfil: normalize_unit_length(filtered_raw)?,
        })
    }

    /// `*FEASIBLE DIRECTION` step: unit projected gradient and the
    /// max-normalised forward-filtered direction (`scalesen.f`, flag 4).
    ///
    /// `raw_direction` is the output of
    /// [`crate::gradient_projection_direction`]; `filtered` is the output of
    /// [`ExplicitFilter::apply`] or [`forward_filter_implicit`].
    pub fn from_feasible_direction(
        raw_direction: &[f64],
        filtered: &[f64],
    ) -> Result<Self, OptError> {
        if raw_direction.len() != filtered.len() {
            return Err(OptError::DimensionMismatch {
                context: "feasible-direction FRD pair",
                expected: raw_direction.len(),
                got: filtered.len(),
            });
        }
        Ok(Self {
            dfdn: normalize_max_absolute(raw_direction)?,
            dfdnfil: normalize_max_absolute(filtered)?,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn unit_length_scaling_matches_scalesen_flag_one() {
        let raw = [120_714.0; 4];
        let scaled = normalize_unit_length(&raw).unwrap();
        for value in scaled {
            assert!((value - 0.5).abs() < 1e-15);
        }
    }

    #[test]
    fn max_absolute_scaling_matches_scalesen_flag_four() {
        let scaled = normalize_max_absolute(&[1.0, -3.0, 2.0]).unwrap();
        assert!((scaled[0] - 1.0 / 3.0).abs() < 1e-15);
        assert!((scaled[1] + 1.0).abs() < 1e-15);
        assert!((scaled[2] - 2.0 / 3.0).abs() < 1e-15);
    }

    #[test]
    fn explicit_filter_of_two_nodes_reproduces_cone_weights() {
        // Two design nodes at distance r/2, unit areas and unit mass.
        let coords = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
        let normals = [[1.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
        let filter =
            ExplicitFilter::from_design_nodes(&coords, &[0, 1], &normals, 2.0, false, None)
                .unwrap();
        let mass = SymmetricMatrix::diagonal(vec![1.0, 1.0]).unwrap();
        let filtered = filter.apply(&mass, &[1.0, 0.0]).unwrap();
        // cone = 0.5, V = 1.5, W M b = [1.0, 0.5].
        assert!((filtered[0] - 1.0 / 1.5).abs() < 1e-15);
        assert!((filtered[1] - 0.5 / 1.5).abs() < 1e-15);
    }

    #[test]
    fn explicit_backward_filter_matches_filterbackward_exp() {
        let coords = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
        let normals = [[1.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
        let filter =
            ExplicitFilter::from_design_nodes(&coords, &[0, 1], &normals, 2.0, false, None)
                .unwrap();
        // W = [[1, 0.5], [0.5, 1]], V = 1.5 on both rows.
        // W V^-1 [3, 0] = W [2, 0] = [2, 1].
        let backward = filter.apply_backward(&[3.0, 0.0]).unwrap();
        assert!((backward[0] - 2.0).abs() < 1e-14);
        assert!((backward[1] - 1.0).abs() < 1e-14);
        // Transpose M W V^-1 with M = diag(1, 2) -> [2, 2].
        let mass = SymmetricMatrix::diagonal(vec![1.0, 2.0]).unwrap();
        let transpose = filter.apply_transpose(&mass, &[3.0, 0.0]).unwrap();
        assert!((transpose[0] - 2.0).abs() < 1e-14);
        assert!((transpose[1] - 2.0).abs() < 1e-14);
        assert!(filter.apply_backward(&[1.0]).is_err());
        assert!(filter.apply_transpose(&mass, &[1.0]).is_err());
    }

    #[test]
    fn backward_implicit_filter_solves_the_assembled_system() {
        let mass = SymmetricMatrix::diagonal(vec![2.0, 4.0]).unwrap();
        let derivative = SymmetricMatrix::diagonal(vec![1.0, 0.5]).unwrap();
        // r = 1: (K + M) = diag(3, 4.5).
        let backward = backward_filter_implicit(&[3.0, 9.0], &mass, &derivative, 1.0).unwrap();
        assert!((backward[0] - 1.0).abs() < 1e-14);
        assert!((backward[1] - 2.0).abs() < 1e-14);
        // Forward keeps the M*b right-hand side: diag(3,4.5) y = [6,36].
        let forward = forward_filter_implicit(&[3.0, 9.0], &mass, &derivative, 1.0).unwrap();
        assert!((forward[0] - 2.0).abs() < 1e-14);
        assert!((forward[1] - 8.0).abs() < 1e-14);
        assert!(backward_filter_implicit(&[1.0], &mass, &derivative, 1.0).is_err());
        assert!(backward_filter_implicit(&[1.0, 2.0], &mass, &derivative, 0.0).is_err());
    }

    #[test]
    fn mass_weighted_sensitivity_solves_m_y_equals_raw() {
        let mass = SymmetricMatrix::diagonal(vec![2.0, 4.0]).unwrap();
        let scaled = mass_weighted_sensitivity(&[6.0, 8.0], &mass).unwrap();
        assert!((scaled[0] - 3.0).abs() < 1e-14);
        assert!((scaled[1] - 2.0).abs() < 1e-14);
        assert!(mass_weighted_sensitivity(&[1.0], &mass).is_err());
    }

    #[test]
    fn implicit_filter_reduces_to_mass_solve_for_zero_derivative() {
        let mass = SymmetricMatrix::diagonal(vec![2.0, 4.0]).unwrap();
        let derivative = SymmetricMatrix::diagonal(vec![0.0, 0.0]).unwrap();
        let filtered = forward_filter_implicit(&[1.0, 1.0], &mass, &derivative, 3.0).unwrap();
        assert!((filtered[0] - 1.0).abs() < 1e-14);
        assert!((filtered[1] - 1.0).abs() < 1e-14);
    }

    #[test]
    fn sensitivity_pair_uses_raw_and_unit_length() {
        let pair = SensitivityFrd::from_raw(&[2.0, -2.0]).unwrap();
        assert_eq!(pair.dfdn, vec![2.0, -2.0]);
        let norm = (pair.dfdnfil[0] * pair.dfdnfil[0] + pair.dfdnfil[1] * pair.dfdnfil[1]).sqrt();
        assert!((norm - 1.0).abs() < 1e-15);
    }

    #[test]
    fn filtered_pair_keeps_the_raw_derivative_and_normalises_the_filtered_one() {
        let pair = SensitivityFrd::from_filtered(&[4.0, 0.0, 0.0], &[1.0, 1.0, 0.0]).unwrap();
        assert_eq!(pair.dfdn, vec![4.0, 0.0, 0.0]);
        assert!((pair.dfdnfil[0] - 0.5_f64.sqrt()).abs() < 1e-15);
        assert!((pair.dfdnfil[1] - 0.5_f64.sqrt()).abs() < 1e-15);
    }
}
