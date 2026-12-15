//! Material-orientation kinematics and `TYPE=ORIENTATION` sensitivities.
//!
//! Original sources followed
//! -------------------------
//!
//! * `src/transformatrix.f` — local material axes from the two `*ORIENTATION`
//!   vectors `xab(1:3)`, `xab(4:6)` (Cartesian system): Gram-Schmidt
//!   orthonormalisation, `e3 = e1 x e2`, columns of the transformation matrix
//!   `a = [e1 e2 e3]`.  This is [`orientation_matrix`].
//! * `src/rotationvector.f` and `src/rotationvectorinv.f` — conversion between
//!   the transformation matrix and the rotation vector, including the
//!   sign/angle conventions (`theta` mapped into `(0, pi)`, tie-breaking at
//!   `theta = pi`).  These are [`rotation_vector`] and [`rotation_matrix`].
//! * `src/objectivemain_se.c` (`icoordinate != 1`, orientation design
//!   variables) — for each `*ORIENTATION` there are three design variables
//!   `Rx`, `Ry`, `Rz`: the rotation-vector components extracted from the
//!   current transformation matrix.  The perturbed orientation is obtained by
//!   adding `distmin = 1e-3` to one rotation-vector component and rebuilding
//!   the matrix (`rotationvectorinv`), i.e. a left rotation
//!   `R(delta) = exp([delta e_axis]_x) R`.  This is
//!   [`perturb_orientation`] with [`ORIENTATION_PERTURBATION`].
//! * `src/sensi_orien.c` — element bookkeeping for orientation design
//!   variables: three design variables per orientation (`ndesi = 3*norien`),
//!   all elements using the orientation are perturbed together.
//! * `src/orthotropic.f`, `src/linel.f` — rotation of the fourth-order
//!   elasticity tensor `D'_ijkl = D_abcd R_ia R_jb R_kc R_ld`; in Voigt form
//!   `D_global = S(R) D_local S(R)^T`.
//!
//! Conventions
//! -----------
//!
//! * `R` has the local axes as **columns** (`local = R^T global`), matching
//!   `ccx_model::Orientation::matrix()` and [`orientation_matrix`].
//! * Stress vectors in this crate are ordered `[sxx, syy, szz, sxy, syz, szx]`
//!   (`calcstress.f`).  `ccx-material`/`ccx-fem` use
//!   `[xx, yy, zz, xy, xz, yz]`; the conversion is
//!   `[0, 1, 2, 3, 5, 4]` (identical to the FRD stress component swap).
//!   Engineering shear strains are stored in the same slot order.
//! * The three design variables are global rotation-vector components
//!   `(Rx, Ry, Rz)` in radians, not Euler angles.  An infinitesimal increment
//!   is `dR = [e_axis]_x R`.
//!
//! Hook for the solver
//! -------------------
//!
//! In `ccx-solver::sensitivity::solve_sensitivity_step`, when
//! `DesignVariables::orientation` is active:
//!
//! 1. collect every `*ORIENTATION` used by elements and create three design
//!    variables per orientation (`Rx`, `Ry`, `Rz`, `writedesi.f` /
//!    `sensi_orien.c`);
//! 2. obtain the nominal matrix with [`orientation_matrix`] (or from the
//!    model orientation) and the six `orab` components representing it via
//!    [`orientation_components`];
//! 3. for a finite-difference driver perturb with [`perturb_orientation`]
//!    `(axis, ±h)`; for an analytic stiffness derivative combine
//!    [`elastic_tensor_orientation_derivative`] with the element `B` matrices
//!    (`K'_e = sum B^T dD/dtheta B detJ w`) and solve
//!    `K du/dtheta = -(dK/dtheta) u + df_load/dtheta`; the orientation only
//!    enters through `D` (and through the geometric/nonlinear tangent terms
//!    in the usual way);
//! 4. for a stress response at fixed converged displacement use
//!    [`stress_orientation_gradient`] or evaluate the perturbed constitutive
//!    law; the FRD component names are `dSXXdRx`... and `dD1dRx`... with the
//!    stress shear order `[sxy, szx, syz]` of `frd_sen.c`.

use crate::error::OptError;

/// Perturbation of the rotation-vector component used by CalculiX
/// (`distmin = 1e-3` in `sensi_orien.c` / `objectivemain_se.c`).
pub const ORIENTATION_PERTURBATION: f64 = 1.0e-3;

/// Voigt tensor pairs for the `ccx-opt` order `[xx, yy, zz, xy, yz, zx]`.
const TENSOR_PAIRS: [(usize, usize); 6] = [(0, 0), (1, 1), (2, 2), (0, 1), (1, 2), (2, 0)];

/// Builds the transformation matrix of `src/transformatrix.f` for a Cartesian
/// orientation: `first` is the local 1-axis, `second` fixes the local 1-2
/// plane and the local 3-axis is `e1 x e2`.
///
/// Returns `R` whose columns are `[e1, e2, e3]`.
pub fn orientation_matrix(first: [f64; 3], second: [f64; 3]) -> Result<[[f64; 3]; 3], OptError> {
    if first
        .iter()
        .chain(second.iter())
        .any(|value| !value.is_finite())
    {
        return Err(OptError::NonFinite("orientation vector"));
    }
    let n1 = norm(first);
    if n1 <= 0.0 {
        return Err(OptError::Message(
            "the first *ORIENTATION vector is zero".into(),
        ));
    }
    let e1 = first.map(|value| value / n1);
    let projection = dot(e1, second);
    let mut e2 = [
        second[0] - projection * e1[0],
        second[1] - projection * e1[1],
        second[2] - projection * e1[2],
    ];
    let n2 = norm(e2);
    if n2 <= 1e-14 {
        return Err(OptError::Message(
            "the two *ORIENTATION vectors are parallel".into(),
        ));
    }
    e2 = e2.map(|value| value / n2);
    let e3 = cross(e1, e2);
    Ok([
        [e1[0], e2[0], e3[0]],
        [e1[1], e2[1], e3[1]],
        [e1[2], e2[2], e3[2]],
    ])
}

/// Sixth `orab` components `[e1, e2]` of the transformation matrix, as stored
/// by `*ORIENTATION` and used by `transformatrix.f`.
pub fn orientation_components(matrix: &[[f64; 3]; 3]) -> Result<[f64; 6], OptError> {
    if matrix.iter().flatten().any(|value| !value.is_finite()) {
        return Err(OptError::NonFinite("orientation matrix"));
    }
    Ok([
        matrix[0][0],
        matrix[1][0],
        matrix[2][0],
        matrix[0][1],
        matrix[1][1],
        matrix[2][1],
    ])
}

/// Rotation vector of a rotation matrix, reproducing `src/rotationvector.f`.
///
/// The rotation angle is mapped into `(0, pi)`; the `theta = pi` sign
/// tie-breaking of the Fortran routine is reproduced.
pub fn rotation_vector(matrix: &[[f64; 3]; 3]) -> Result<[f64; 3], OptError> {
    if matrix.iter().flatten().any(|value| !value.is_finite()) {
        return Err(OptError::NonFinite("rotation matrix"));
    }
    let trace = matrix[0][0] + matrix[1][1] + matrix[2][2];
    let (q1, q2, q3, q4) = if trace > 0.0 {
        let q1 = (trace + 1.0).max(0.0).sqrt() / 2.0;
        let denominator = 4.0 * q1;
        (
            q1,
            (matrix[2][1] - matrix[1][2]) / denominator,
            (matrix[0][2] - matrix[2][0]) / denominator,
            (matrix[1][0] - matrix[0][1]) / denominator,
        )
    } else if matrix[0][0] > matrix[1][1] && matrix[0][0] > matrix[2][2] {
        let q2 = (matrix[0][0] - matrix[1][1] - matrix[2][2] + 1.0)
            .max(0.0)
            .sqrt()
            / 2.0;
        let denominator = 4.0 * q2;
        (
            (matrix[2][1] - matrix[1][2]) / denominator,
            q2,
            (matrix[0][1] + matrix[1][0]) / denominator,
            (matrix[0][2] + matrix[2][0]) / denominator,
        )
    } else if matrix[1][1] > matrix[2][2] {
        let q3 = (-matrix[0][0] + matrix[1][1] - matrix[2][2] + 1.0)
            .max(0.0)
            .sqrt()
            / 2.0;
        let denominator = 4.0 * q3;
        (
            (matrix[0][2] - matrix[2][0]) / denominator,
            (matrix[0][1] + matrix[1][0]) / denominator,
            q3,
            (matrix[1][2] + matrix[2][1]) / denominator,
        )
    } else {
        let q4 = (-matrix[0][0] - matrix[1][1] + matrix[2][2] + 1.0)
            .max(0.0)
            .sqrt()
            / 2.0;
        let denominator = 4.0 * q4;
        (
            (matrix[1][0] - matrix[0][1]) / denominator,
            (matrix[0][2] + matrix[2][0]) / denominator,
            (matrix[1][2] + matrix[2][1]) / denominator,
            q4,
        )
    };
    let length = (q2 * q2 + q3 * q3 + q4 * q4).sqrt();
    let pi = std::f64::consts::PI;
    let mut theta = 2.0 * q1.clamp(-1.0, 1.0).acos();
    let (mut x, mut y, mut z) = (q2, q3, q4);
    if theta > pi {
        theta = 2.0 * pi - theta;
        x = -x;
        y = -y;
        z = -z;
    }
    let (mut vx, mut vy, mut vz) = if length != 0.0 {
        (theta * x / length, theta * y / length, theta * z / length)
    } else {
        (0.0, 0.0, 0.0)
    };
    if theta == pi {
        if vx < 0.0 {
            vx = -vx;
            vy = -vy;
            vz = -vz;
        } else if vx == 0.0 {
            if vy < 0.0 {
                vy = -vy;
                vz = -vz;
            } else if vy == 0.0 && vz < 0.0 {
                vz = -vz;
            }
        }
    }
    if !vx.is_finite() || !vy.is_finite() || !vz.is_finite() {
        return Err(OptError::NonFinite("rotation vector"));
    }
    Ok([vx, vy, vz])
}

/// Rotation matrix of a rotation vector, reproducing `src/rotationvectorinv.f`.
pub fn rotation_matrix(vector: &[f64; 3]) -> Result<[[f64; 3]; 3], OptError> {
    if vector.iter().any(|value| !value.is_finite()) {
        return Err(OptError::NonFinite("rotation vector"));
    }
    let [v1, v2, v3] = *vector;
    let theta = (v1 * v1 + v2 * v2 + v3 * v3).sqrt();
    if theta == 0.0 {
        return Ok([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]);
    }
    let dc = theta.cos();
    let ds = theta.sin();
    let theta_squared = theta * theta;
    let omc = 1.0 - dc;
    Ok([
        [
            dc + omc * v1 * v1 / theta_squared,
            omc * v1 * v2 / theta_squared - ds * v3 / theta,
            omc * v1 * v3 / theta_squared + ds * v2 / theta,
        ],
        [
            omc * v2 * v1 / theta_squared + ds * v3 / theta,
            dc + omc * v2 * v2 / theta_squared,
            omc * v2 * v3 / theta_squared - ds * v1 / theta,
        ],
        [
            omc * v3 * v1 / theta_squared - ds * v2 / theta,
            omc * v3 * v2 / theta_squared + ds * v1 / theta,
            dc + omc * v3 * v3 / theta_squared,
        ],
    ])
}

/// Perturbs the rotation-vector component `axis` by `delta` and rebuilds the
/// orientation matrix, exactly like the orientation branch of
/// `objectivemain_se.c`.
///
/// `axis` is `0` (`Rx`), `1` (`Ry`) or `2` (`Rz`).  The result is
/// `exp([delta e_axis]_x) * matrix`.
pub fn perturb_orientation(
    matrix: &[[f64; 3]; 3],
    axis: usize,
    delta: f64,
) -> Result<[[f64; 3]; 3], OptError> {
    if axis >= 3 {
        return Err(OptError::DimensionMismatch {
            context: "orientation rotation axis",
            expected: 3,
            got: axis + 1,
        });
    }
    if !delta.is_finite() {
        return Err(OptError::NonFinite("orientation perturbation"));
    }
    let mut vector = rotation_vector(matrix)?;
    vector[axis] += delta;
    rotation_matrix(&vector)
}

/// Derivative `dR/dv_axis` of the orientation matrix with respect to one
/// rotation-vector component at the current orientation.
///
/// This differentiates the Rodrigues formula of `src/rotationvectorinv.f`
/// with respect to `v` (not a simple left rotation), which is exactly the
/// perturbation performed by `objectivemain_se.c` when it adds `distmin` to
/// `rotvec(axis)` and rebuilds the matrix.
pub fn orientation_matrix_derivative(
    matrix: &[[f64; 3]; 3],
    axis: usize,
) -> Result<[[f64; 3]; 3], OptError> {
    if axis >= 3 {
        return Err(OptError::DimensionMismatch {
            context: "orientation rotation axis",
            expected: 3,
            got: axis + 1,
        });
    }
    if matrix.iter().flatten().any(|value| !value.is_finite()) {
        return Err(OptError::NonFinite("orientation matrix"));
    }
    let vector = rotation_vector(matrix)?;
    let [v1, v2, v3] = vector;
    let mut basis = [[0.0; 3]; 3];
    match axis {
        0 => {
            basis[1][2] = -1.0;
            basis[2][1] = 1.0;
        }
        1 => {
            basis[0][2] = 1.0;
            basis[2][0] = -1.0;
        }
        _ => {
            basis[0][1] = -1.0;
            basis[1][0] = 1.0;
        }
    }
    let theta_squared = v1 * v1 + v2 * v2 + v3 * v3;
    if theta_squared <= 1e-24 {
        return Ok(basis);
    }
    let theta = theta_squared.sqrt();
    let sin_theta = theta.sin();
    let cos_theta = theta.cos();
    let a = sin_theta / theta;
    let b = (1.0 - cos_theta) / theta_squared;
    let da = (cos_theta - a) * vector[axis] / theta_squared;
    let db = (a - 2.0 * b) * vector[axis] / theta_squared;

    // K = [v]_x, K^2 = v v^T - theta^2 I.
    let k = [[0.0, -v3, v2], [v3, 0.0, -v1], [-v2, v1, 0.0]];
    let k2 = [
        [-theta_squared + v1 * v1, v1 * v2, v1 * v3],
        [v2 * v1, -theta_squared + v2 * v2, v2 * v3],
        [v3 * v1, v3 * v2, -theta_squared + v3 * v3],
    ];
    let basis_k = multiply3(&basis, &k);
    let k_basis = multiply3(&k, &basis);
    let mut derivative = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            derivative[i][j] = da * k[i][j]
                + a * basis[i][j]
                + db * k2[i][j]
                + b * (basis_k[i][j] + k_basis[i][j]);
        }
    }
    if derivative.iter().flatten().any(|value| !value.is_finite()) {
        return Err(OptError::NonFinite("orientation matrix derivative"));
    }
    Ok(derivative)
}

/// Voigt stress transform `S` with `sigma_global = S sigma_local` in the
/// `[xx, yy, zz, xy, yz, zx]` order.
///
/// The columns of `matrix` are the local axes (`local = R^T global`).  The
/// formula is the fourth-order tensor rotation reduced to Voigt form; shear
/// stress components are physical stresses (not doubled).
pub fn stress_transform(matrix: &[[f64; 3]; 3]) -> [[f64; 6]; 6] {
    let mut transform = [[0.0; 6]; 6];
    for (row, (i, j)) in TENSOR_PAIRS.iter().copied().enumerate() {
        for (column, (k, l)) in TENSOR_PAIRS.iter().copied().enumerate() {
            transform[row][column] = if k == l {
                matrix[i][k] * matrix[j][k]
            } else {
                matrix[i][k] * matrix[j][l] + matrix[i][l] * matrix[j][k]
            };
        }
    }
    transform
}

/// Voigt engineering-strain transform (transpose of [`stress_transform`]):
/// `epsilon_global = S^T epsilon_local`.
pub fn strain_transform(matrix: &[[f64; 3]; 3]) -> [[f64; 6]; 6] {
    transpose6(&stress_transform(matrix))
}

/// Rotates a stress tensor from local material axes to global axes.
pub fn rotate_stress(matrix: &[[f64; 3]; 3], stress_local: &[f64; 6]) -> [f64; 6] {
    multiply6(&stress_transform(matrix), stress_local)
}

/// Rotates an engineering strain vector from local material axes to global
/// axes (shear components are `gamma = 2 epsilon`).
pub fn rotate_strain(matrix: &[[f64; 3]; 3], strain_local: &[f64; 6]) -> [f64; 6] {
    multiply6(&strain_transform(matrix), strain_local)
}

/// Rotates a global stress tensor into the local material axes.
pub fn stress_to_local(matrix: &[[f64; 3]; 3], stress_global: &[f64; 6]) -> [f64; 6] {
    let inverse = transpose3(matrix);
    rotate_stress(&inverse, stress_global)
}

/// Rotates a global engineering strain vector into the local material axes.
pub fn strain_to_local(matrix: &[[f64; 3]; 3], strain_global: &[f64; 6]) -> [f64; 6] {
    let inverse = transpose3(matrix);
    rotate_strain(&inverse, strain_global)
}

/// Rotated 6x6 elasticity matrix `D_global = S(R) D_local S(R)^T`.
pub fn elastic_tensor(local_d: &[[f64; 6]; 6], matrix: &[[f64; 3]; 3]) -> [[f64; 6]; 6] {
    let transform = stress_transform(matrix);
    let mut intermediate = [[0.0; 6]; 6];
    for row in 0..6 {
        for column in 0..6 {
            intermediate[row][column] =
                (0..6).map(|k| transform[row][k] * local_d[k][column]).sum();
        }
    }
    let transform_transpose = transpose6(&transform);
    let mut result = [[0.0; 6]; 6];
    for row in 0..6 {
        for column in 0..6 {
            result[row][column] = (0..6)
                .map(|k| intermediate[row][k] * transform_transpose[k][column])
                .sum();
        }
    }
    result
}

fn stress_transform_derivative(
    matrix: &[[f64; 3]; 3],
    axis: usize,
) -> Result<[[f64; 6]; 6], OptError> {
    let derivative = orientation_matrix_derivative(matrix, axis)?;
    let mut result = [[0.0; 6]; 6];
    for (row, (i, j)) in TENSOR_PAIRS.iter().copied().enumerate() {
        for (column, (k, l)) in TENSOR_PAIRS.iter().copied().enumerate() {
            result[row][column] = if k == l {
                derivative[i][k] * matrix[j][k] + matrix[i][k] * derivative[j][k]
            } else {
                derivative[i][k] * matrix[j][l]
                    + matrix[i][k] * derivative[j][l]
                    + derivative[i][l] * matrix[j][k]
                    + matrix[i][l] * derivative[j][k]
            };
        }
    }
    Ok(result)
}

/// Analytic derivative `dD_global/dtheta_axis` of the rotated elasticity
/// matrix, with `dR = [e_axis]_x R`.
pub fn elastic_tensor_orientation_derivative(
    local_d: &[[f64; 6]; 6],
    matrix: &[[f64; 3]; 3],
    axis: usize,
) -> Result<[[f64; 6]; 6], OptError> {
    if local_d.iter().flatten().any(|value| !value.is_finite()) {
        return Err(OptError::NonFinite("elastic tensor"));
    }
    let transform = stress_transform(matrix);
    let transform_transpose = transpose6(&transform);
    let derivative = stress_transform_derivative(matrix, axis)?;
    let derivative_transpose = transpose6(&derivative);

    let mut term1 = [[0.0; 6]; 6];
    for row in 0..6 {
        for column in 0..6 {
            term1[row][column] = (0..6)
                .map(|k| derivative[row][k] * local_d[k][column])
                .sum();
        }
    }
    let mut result = [[0.0; 6]; 6];
    for row in 0..6 {
        for column in 0..6 {
            let first: f64 = (0..6)
                .map(|k| term1[row][k] * transform_transpose[k][column])
                .sum();
            // Second term S D dS^T.
            let second_term: f64 = (0..6)
                .map(|k| {
                    (0..6)
                        .map(|m| transform[row][m] * local_d[m][k])
                        .sum::<f64>()
                        * derivative_transpose[k][column]
                })
                .sum();
            result[row][column] = first + second_term;
        }
    }
    if result.iter().flatten().any(|value| !value.is_finite()) {
        return Err(OptError::NonFinite("elastic tensor orientation derivative"));
    }
    Ok(result)
}

/// All three analytic derivatives `[d/dRx, d/dRy, d/dRz]` of the rotated
/// elasticity matrix.
pub fn elastic_tensor_orientation_gradient(
    local_d: &[[f64; 6]; 6],
    matrix: &[[f64; 3]; 3],
) -> Result<[[[f64; 6]; 6]; 3], OptError> {
    Ok([
        elastic_tensor_orientation_derivative(local_d, matrix, 0)?,
        elastic_tensor_orientation_derivative(local_d, matrix, 1)?,
        elastic_tensor_orientation_derivative(local_d, matrix, 2)?,
    ])
}

/// Central finite-difference version of
/// [`elastic_tensor_orientation_gradient`] using [`perturb_orientation`].
pub fn elastic_tensor_orientation_gradient_fd(
    local_d: &[[f64; 6]; 6],
    matrix: &[[f64; 3]; 3],
    step: f64,
) -> Result<[[[f64; 6]; 6]; 3], OptError> {
    if !step.is_finite() || step <= 0.0 {
        return Err(OptError::InvalidStep(step));
    }
    let mut gradient = [[[0.0; 6]; 6]; 3];
    for (axis, gradient_axis) in gradient.iter_mut().enumerate() {
        let plus_matrix = perturb_orientation(matrix, axis, step)?;
        let minus_matrix = perturb_orientation(matrix, axis, -step)?;
        let plus = elastic_tensor(local_d, &plus_matrix);
        let minus = elastic_tensor(local_d, &minus_matrix);
        for (row, gradient_row) in gradient_axis.iter_mut().enumerate() {
            for (column, value) in gradient_row.iter_mut().enumerate() {
                *value = (plus[row][column] - minus[row][column]) / (2.0 * step);
            }
        }
    }
    Ok(gradient)
}

/// Derivative of the local-to-global rotated stress when the local stress
/// state is held fixed: `dS/dtheta_axis * stress_local`.
pub fn rotated_stress_derivative(
    stress_local: &[f64; 6],
    matrix: &[[f64; 3]; 3],
    axis: usize,
) -> Result<[f64; 6], OptError> {
    if stress_local.iter().any(|value| !value.is_finite()) {
        return Err(OptError::NonFinite("stress tensor"));
    }
    let derivative = stress_transform_derivative(matrix, axis)?;
    let result = multiply6(&derivative, stress_local);
    if result.iter().any(|value| !value.is_finite()) {
        return Err(OptError::NonFinite("rotated stress derivative"));
    }
    Ok(result)
}

/// Derivative of the global stress at fixed global engineering strain:
/// `dD_global/dtheta_axis * strain_global` (linear elasticity).
pub fn stress_orientation_derivative(
    local_d: &[[f64; 6]; 6],
    strain_global: &[f64; 6],
    matrix: &[[f64; 3]; 3],
    axis: usize,
) -> Result<[f64; 6], OptError> {
    if strain_global.iter().any(|value| !value.is_finite()) {
        return Err(OptError::NonFinite("strain tensor"));
    }
    let derivative = elastic_tensor_orientation_derivative(local_d, matrix, axis)?;
    let result = multiply6(&derivative, strain_global);
    if result.iter().any(|value| !value.is_finite()) {
        return Err(OptError::NonFinite("stress orientation derivative"));
    }
    Ok(result)
}

/// All three derivatives `[d sigma/dRx, d sigma/dRy, d sigma/dRz]` at fixed
/// global strain.
pub fn stress_orientation_gradient(
    local_d: &[[f64; 6]; 6],
    strain_global: &[f64; 6],
    matrix: &[[f64; 3]; 3],
) -> Result<[[f64; 6]; 3], OptError> {
    Ok([
        stress_orientation_derivative(local_d, strain_global, matrix, 0)?,
        stress_orientation_derivative(local_d, strain_global, matrix, 1)?,
        stress_orientation_derivative(local_d, strain_global, matrix, 2)?,
    ])
}

/// Central finite-difference gradient of a scalar response as a function of
/// the orientation rotation vector.
///
/// The closure receives a perturbed orientation matrix; the default step used
/// by CalculiX is [`ORIENTATION_PERTURBATION`] (although CalculiX uses a
/// one-sided difference, the central difference is second-order accurate).
pub fn orientation_finite_difference_sensitivity<F>(
    matrix: &[[f64; 3]; 3],
    step: f64,
    mut evaluate: F,
) -> Result<[f64; 3], OptError>
where
    F: FnMut(&[[f64; 3]; 3]) -> Result<f64, OptError>,
{
    if !step.is_finite() || step <= 0.0 {
        return Err(OptError::InvalidStep(step));
    }
    let mut gradient = [0.0; 3];
    for (axis, value) in gradient.iter_mut().enumerate() {
        let plus = perturb_orientation(matrix, axis, step)?;
        let minus = perturb_orientation(matrix, axis, -step)?;
        let plus_value = evaluate(&plus)?;
        let minus_value = evaluate(&minus)?;
        if !plus_value.is_finite() || !minus_value.is_finite() {
            return Err(OptError::NonFinite("orientation response"));
        }
        *value = (plus_value - minus_value) / (2.0 * step);
        if !value.is_finite() {
            return Err(OptError::NonFinite("orientation sensitivity"));
        }
    }
    Ok(gradient)
}

/// One-sided forward finite-difference gradient of a scalar response,
/// reproducing the `distmin` perturbation of `objectivemain_se.c`:
/// `(f(perturb(h)) - f(0)) / h` for each rotation-vector component.
///
/// With [`ORIENTATION_PERTURBATION`] (`1e-3`) this matches the CalculiX
/// reference sensitivities (including their `O(h)` truncation error), whereas
/// [`orientation_finite_difference_sensitivity`] is central and second-order
/// accurate.
pub fn orientation_forward_difference_sensitivity<F>(
    matrix: &[[f64; 3]; 3],
    step: f64,
    mut evaluate: F,
) -> Result<[f64; 3], OptError>
where
    F: FnMut(&[[f64; 3]; 3]) -> Result<f64, OptError>,
{
    if !step.is_finite() || step <= 0.0 {
        return Err(OptError::InvalidStep(step));
    }
    let base = evaluate(matrix)?;
    if !base.is_finite() {
        return Err(OptError::NonFinite("orientation response"));
    }
    let mut gradient = [0.0; 3];
    for (axis, value) in gradient.iter_mut().enumerate() {
        let plus = perturb_orientation(matrix, axis, step)?;
        let plus_value = evaluate(&plus)?;
        if !plus_value.is_finite() {
            return Err(OptError::NonFinite("orientation response"));
        }
        *value = (plus_value - base) / step;
        if !value.is_finite() {
            return Err(OptError::NonFinite("orientation sensitivity"));
        }
    }
    Ok(gradient)
}

fn dot(left: [f64; 3], right: [f64; 3]) -> f64 {
    left[0] * right[0] + left[1] * right[1] + left[2] * right[2]
}

fn cross(left: [f64; 3], right: [f64; 3]) -> [f64; 3] {
    [
        left[1] * right[2] - left[2] * right[1],
        left[2] * right[0] - left[0] * right[2],
        left[0] * right[1] - left[1] * right[0],
    ]
}

fn norm(vector: [f64; 3]) -> f64 {
    dot(vector, vector).sqrt()
}

fn multiply3(left: &[[f64; 3]; 3], right: &[[f64; 3]; 3]) -> [[f64; 3]; 3] {
    let mut out = [[0.0; 3]; 3];
    for (i, row) in out.iter_mut().enumerate() {
        for (j, value) in row.iter_mut().enumerate() {
            *value = (0..3).map(|k| left[i][k] * right[k][j]).sum();
        }
    }
    out
}

fn transpose3(matrix: &[[f64; 3]; 3]) -> [[f64; 3]; 3] {
    let mut out = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            out[i][j] = matrix[j][i];
        }
    }
    out
}

fn transpose6(matrix: &[[f64; 6]; 6]) -> [[f64; 6]; 6] {
    let mut out = [[0.0; 6]; 6];
    for i in 0..6 {
        for j in 0..6 {
            out[i][j] = matrix[j][i];
        }
    }
    out
}

fn multiply6(matrix: &[[f64; 6]; 6], vector: &[f64; 6]) -> [f64; 6] {
    let mut out = [0.0; 6];
    for (i, value) in out.iter_mut().enumerate() {
        *value = (0..6).map(|j| matrix[i][j] * vector[j]).sum();
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn orthotropic() -> [[f64; 6]; 6] {
        [
            [500_000.0, 157_200.0, 157_200.0, 0.0, 0.0, 0.0],
            [157_200.0, 400_000.0, 157_200.0, 0.0, 0.0, 0.0],
            [157_200.0, 157_200.0, 300_000.0, 0.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, 126_200.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, 0.0, 126_200.0, 0.0],
            [0.0, 0.0, 0.0, 0.0, 0.0, 126_200.0],
        ]
    }

    fn max_difference(left: &[[f64; 6]; 6], right: &[[f64; 6]; 6]) -> f64 {
        left.iter()
            .zip(right.iter())
            .flat_map(|(lrow, rrow)| lrow.iter().zip(rrow.iter()))
            .map(|(l, r)| (l - r).abs())
            .fold(0.0, f64::max)
    }

    fn max_difference3(left: &[[f64; 3]; 3], right: &[[f64; 3]; 3]) -> f64 {
        left.iter()
            .zip(right.iter())
            .flat_map(|(lrow, rrow)| lrow.iter().zip(rrow.iter()))
            .map(|(l, r)| (l - r).abs())
            .fold(0.0, f64::max)
    }

    #[test]
    fn orientation_matrix_orthonormalises_like_transformatrix() {
        let matrix = orientation_matrix([2.0, 0.0, 0.0], [1.0, 2.0, 0.0]).unwrap();
        assert!((matrix[0][0] - 1.0).abs() < 1e-15);
        assert!((matrix[1][1] - 1.0).abs() < 1e-15);
        assert!((matrix[2][2] - 1.0).abs() < 1e-15);
        let components = orientation_components(&matrix).unwrap();
        assert_eq!(components, [1.0, 0.0, 0.0, 0.0, 1.0, 0.0]);
        // Rotated 45 degrees in xy.
        let matrix = orientation_matrix([1.0, 1.0, 0.0], [-1.0, 1.0, 0.0]).unwrap();
        let r = 0.5_f64.sqrt();
        assert!((matrix[0][0] - r).abs() < 1e-15);
        assert!((matrix[1][0] - r).abs() < 1e-15);
        assert!((matrix[0][1] + r).abs() < 1e-15);
        assert!((matrix[1][1] - r).abs() < 1e-15);
        assert!(orientation_matrix([0.0; 3], [1.0, 0.0, 0.0]).is_err());
        assert!(orientation_matrix([1.0, 0.0, 0.0], [2.0, 0.0, 0.0]).is_err());
    }

    #[test]
    fn rotation_vector_round_trips_with_rotation_matrix() {
        for vector in [
            [0.0, 0.0, 0.3],
            [0.1, -0.2, 0.4],
            [1.2, 0.3, -0.7],
            [-0.05, 0.0, 0.0],
        ] {
            let matrix = rotation_matrix(&vector).unwrap();
            let recovered = rotation_vector(&matrix).unwrap();
            for axis in 0..3 {
                assert!(
                    (recovered[axis] - vector[axis]).abs() < 1e-12,
                    "{recovered:?} vs {vector:?}"
                );
            }
            let rebuilt = orientation_matrix(
                [matrix[0][0], matrix[1][0], matrix[2][0]],
                [matrix[0][1], matrix[1][1], matrix[2][1]],
            )
            .unwrap();
            assert!(max_difference3(&matrix, &rebuilt) < 1e-14);
        }
        let identity = rotation_matrix(&[0.0, 0.0, 0.0]).unwrap();
        assert_eq!(
            identity,
            [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
        );
        assert_eq!(rotation_vector(&identity).unwrap(), [0.0, 0.0, 0.0]);
    }

    #[test]
    fn perturbation_matches_left_rotation_generator() {
        let matrix = rotation_matrix(&[0.2, -0.1, 0.3]).unwrap();
        let step = 1e-6;
        for axis in 0..3 {
            let plus = perturb_orientation(&matrix, axis, step).unwrap();
            let minus = perturb_orientation(&matrix, axis, -step).unwrap();
            let analytic = orientation_matrix_derivative(&matrix, axis).unwrap();
            for i in 0..3 {
                for j in 0..3 {
                    let numeric = (plus[i][j] - minus[i][j]) / (2.0 * step);
                    assert!((numeric - analytic[i][j]).abs() < 1e-8);
                }
            }
        }
    }

    #[test]
    fn stress_and_strain_transform_are_inverse_and_isotropic_preserving() {
        let matrix = rotation_matrix(&[0.3, 0.2, -0.4]).unwrap();
        let stress = [100.0, -30.0, 20.0, 15.0, -7.0, 11.0];
        let global = rotate_stress(&matrix, &stress);
        let local = stress_to_local(&matrix, &global);
        for index in 0..6 {
            assert!((local[index] - stress[index]).abs() < 1e-12);
        }
        let strain = [0.01, -0.002, 0.003, 0.004, -0.001, 0.002];
        let global_strain = rotate_strain(&matrix, &strain);
        let local_strain = strain_to_local(&matrix, &global_strain);
        for index in 0..6 {
            assert!((local_strain[index] - strain[index]).abs() < 1e-12);
        }
        // Isotropic stiffness is invariant under rotation.
        let lambda = 100.0;
        let mu = 50.0;
        let d = lambda + 2.0 * mu;
        let isotropic = [
            [d, lambda, lambda, 0.0, 0.0, 0.0],
            [lambda, d, lambda, 0.0, 0.0, 0.0],
            [lambda, lambda, d, 0.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, mu, 0.0, 0.0],
            [0.0, 0.0, 0.0, 0.0, mu, 0.0],
            [0.0, 0.0, 0.0, 0.0, 0.0, mu],
        ];
        let rotated = elastic_tensor(&isotropic, &matrix);
        assert!(max_difference(&isotropic, &rotated) < 1e-9);
    }

    #[test]
    fn elastic_tensor_derivative_matches_finite_difference() {
        let local_d = orthotropic();
        let matrix = rotation_matrix(&[0.2, -0.15, 0.35]).unwrap();
        let analytic = elastic_tensor_orientation_gradient(&local_d, &matrix).unwrap();
        let numeric = elastic_tensor_orientation_gradient_fd(&local_d, &matrix, 1e-6).unwrap();
        for axis in 0..3 {
            let scale = analytic[axis]
                .iter()
                .flatten()
                .fold(1.0_f64, |acc, value| acc.max(value.abs()));
            let diff = max_difference(&analytic[axis], &numeric[axis]);
            assert!(
                diff < 1e-5 * scale,
                "axis {axis}: diff {diff} scale {scale}"
            );
        }
    }

    #[test]
    fn stress_orientation_derivative_matches_finite_difference() {
        let local_d = orthotropic();
        let matrix = rotation_matrix(&[0.0, 0.0, 0.25]).unwrap();
        let strain_global = [0.002, -0.001, 0.0005, 0.001, -0.0008, 0.0003];
        // Finite-difference of D(theta) * strain at fixed global strain.
        let perturbed_plus = perturb_orientation(&matrix, 2, 1e-6).unwrap();
        let perturbed_minus = perturb_orientation(&matrix, 2, -1e-6).unwrap();
        let stress_plus = multiply6(&elastic_tensor(&local_d, &perturbed_plus), &strain_global);
        let stress_minus = multiply6(&elastic_tensor(&local_d, &perturbed_minus), &strain_global);
        let numeric: [f64; 6] =
            std::array::from_fn(|i| (stress_plus[i] - stress_minus[i]) / (2.0e-6));
        let analytic = stress_orientation_derivative(&local_d, &strain_global, &matrix, 2).unwrap();
        for i in 0..6 {
            assert!(
                (analytic[i] - numeric[i]).abs() < 1e-4,
                "component {i}: {} vs {}",
                analytic[i],
                numeric[i]
            );
        }
    }

    #[test]
    fn rotated_stress_derivative_matches_finite_difference() {
        let matrix = rotation_matrix(&[0.1, 0.2, -0.3]).unwrap();
        let stress_local = [120.0, -40.0, 30.0, 10.0, 5.0, -8.0];
        for axis in 0..3 {
            let step = 1e-6;
            let plus = rotate_stress(
                &perturb_orientation(&matrix, axis, step).unwrap(),
                &stress_local,
            );
            let minus = rotate_stress(
                &perturb_orientation(&matrix, axis, -step).unwrap(),
                &stress_local,
            );
            let numeric: [f64; 6] = std::array::from_fn(|i| (plus[i] - minus[i]) / (2.0 * step));
            let analytic = rotated_stress_derivative(&stress_local, &matrix, axis).unwrap();
            for i in 0..6 {
                assert!((analytic[i] - numeric[i]).abs() < 1e-5);
            }
        }
    }

    #[test]
    fn orientation_finite_difference_scalar_response() {
        // Scalar response = first component of D_global * strain.
        let local_d = orthotropic();
        let matrix = rotation_matrix(&[0.1, -0.2, 0.3]).unwrap();
        let strain = [0.001, 0.0005, -0.0002, 0.0003, 0.0001, -0.0002];
        let eval = |candidate: &[[f64; 3]; 3]| {
            let d = elastic_tensor(&local_d, candidate);
            Ok(multiply6(&d, &strain)[0])
        };
        let numeric = orientation_finite_difference_sensitivity(&matrix, 1e-5, eval).unwrap();
        let analytic = stress_orientation_gradient(&local_d, &strain, &matrix).unwrap();
        for axis in 0..3 {
            assert!((numeric[axis] - analytic[axis][0]).abs() < 1e-5);
        }
    }

    #[test]
    fn forward_difference_matches_linear_small_step() {
        let local_d = orthotropic();
        let matrix = rotation_matrix(&[0.0, 0.0, 0.0]).unwrap();
        let strain = [0.001, -0.0005, 0.0002, 0.0001, -0.0002, 0.0003];
        let eval = |candidate: &[[f64; 3]; 3]| {
            let d = elastic_tensor(&local_d, candidate);
            Ok(multiply6(&d, &strain)[0])
        };
        let forward = orientation_forward_difference_sensitivity(&matrix, 1e-8, eval).unwrap();
        let analytic = stress_orientation_gradient(&local_d, &strain, &matrix).unwrap();
        for axis in 0..3 {
            let tolerance = 1e-4 * (1.0 + analytic[axis][0].abs());
            assert!(
                (forward[axis] - analytic[axis][0]).abs() <= tolerance,
                "axis {axis}: {} vs {}",
                forward[axis],
                analytic[axis][0]
            );
        }
    }

    #[test]
    fn invalid_orientation_inputs_are_reported() {
        let matrix = rotation_matrix(&[0.0, 0.0, 0.0]).unwrap();
        assert!(perturb_orientation(&matrix, 3, 1e-3).is_err());
        assert!(perturb_orientation(&matrix, 0, f64::NAN).is_err());
        assert!(orientation_finite_difference_sensitivity(&matrix, 0.0, |_| Ok(0.0)).is_err());
        assert!(rotation_vector(&[[f64::NAN; 3]; 3]).is_err());
        assert!(rotation_matrix(&[f64::INFINITY, 0.0, 0.0]).is_err());
        assert!(orientation_components(&[[f64::NAN; 3]; 3]).is_err());
    }
}
