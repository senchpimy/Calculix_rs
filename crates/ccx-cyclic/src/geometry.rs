//! Minimal rigid-body geometry helpers.
//!
//! The port deliberately avoids a linear algebra crate (see
//! `rust/AGENT_GUIDE.md`), and 3×3 rotations are all the cyclic symmetry
//! handling needs.

/// `a - b`.
pub(crate) fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

/// Scalar product.
pub(crate) fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// Euclidean norm.
pub(crate) fn norm(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

/// Distance between two points.
pub(crate) fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    norm(sub(a, b))
}

/// `R * v` with `R` row-major.
pub(crate) fn apply(m: [[f64; 3]; 3], v: [f64; 3]) -> [f64; 3] {
    [
        m[0][0] * v[0] + m[0][1] * v[1] + m[0][2] * v[2],
        m[1][0] * v[0] + m[1][1] * v[1] + m[1][2] * v[2],
        m[2][0] * v[0] + m[2][1] * v[1] + m[2][2] * v[2],
    ]
}

/// Rotate the *point* `p` about `origin` with the rotation matrix `m`.
pub(crate) fn rotate_point(p: [f64; 3], origin: [f64; 3], m: [[f64; 3]; 3]) -> [f64; 3] {
    let v = apply(m, sub(p, origin));
    [origin[0] + v[0], origin[1] + v[1], origin[2] + v[2]]
}

/// Cylindrical coordinates of `p` with respect to the axis
/// (`origin`, `axis`): the axial coordinate `z = (p-origin).axis` and the
/// radius `r`, exactly as `zcs`/`rcs` in
/// `src/cyclicsymmetrymodels.f:539-547`.
pub(crate) fn cylindrical(p: [f64; 3], origin: [f64; 3], axis: [f64; 3]) -> (f64, f64) {
    let v = sub(p, origin);
    let z = dot(v, axis);
    let radial = [v[0] - z * axis[0], v[1] - z * axis[1], v[2] - z * axis[2]];
    (norm(radial), z)
}

/// Right-handed rotation matrix of angle `angle_rad` about the **unit**
/// vector `axis`.
///
/// `R = cos(a) I + sin(a) [n]x + (1-cos(a)) n n^T`
///
/// This is the matrix `c(i,j)` assembled by CalculiX in
/// `src/cyclicsymmetrymodels.f:1145-1157` (its `e(:,:,:)` is the
/// Levi-Civita tensor and `d` the unit matrix).
pub(crate) fn rotation_matrix(angle_rad: f64, axis: [f64; 3]) -> [[f64; 3]; 3] {
    let c = angle_rad.cos();
    let s = angle_rad.sin();
    let t = 1.0 - c;
    let [x, y, z] = axis;
    [
        [c + t * x * x, t * x * y - s * z, t * x * z + s * y],
        [t * x * y + s * z, c + t * y * y, t * y * z - s * x],
        [t * x * z - s * y, t * y * z + s * x, c + t * z * z],
    ]
}

#[cfg(test)]
mod tests {
    use super::*;

    fn assert_close(actual: f64, expected: f64, eps: f64) {
        assert!((actual - expected).abs() <= eps, "{actual} != {expected}");
    }

    #[test]
    fn rotation_by_zero_is_the_identity() {
        let m = rotation_matrix(0.0, [0.3, -0.5, 0.8]);
        for (i, row) in m.iter().enumerate() {
            for (j, &value) in row.iter().enumerate() {
                assert_close(value, if i == j { 1.0 } else { 0.0 }, 0.0);
            }
        }
    }

    #[test]
    fn quarter_turn_about_z_is_counter_clockwise() {
        let m = rotation_matrix(std::f64::consts::FRAC_PI_2, [0.0, 0.0, 1.0]);
        let y = apply(m, [1.0, 0.0, 0.0]);
        assert_close(y[0], 0.0, 1e-15);
        assert_close(y[1], 1.0, 1e-15);
        let x = apply(m, [0.0, 1.0, 0.0]);
        assert_close(x[0], -1.0, 1e-15);
        assert_close(x[1], 0.0, 1e-15);
    }

    #[test]
    fn the_axis_is_invariant_and_angles_add_up() {
        let n = [
            1.0 / 3.0_f64.sqrt(),
            -1.0 / 3.0_f64.sqrt(),
            1.0 / 3.0_f64.sqrt(),
        ];
        let m = rotation_matrix(0.7, n);
        let on_axis = apply(m, n);
        for i in 0..3 {
            assert_close(on_axis[i], n[i], 1e-15);
        }
        let twice = apply(m, apply(m, [1.0, 2.0, -3.0]));
        let direct = apply(rotation_matrix(1.4, n), [1.0, 2.0, -3.0]);
        for i in 0..3 {
            assert_close(twice[i], direct[i], 1e-14);
        }
    }

    #[test]
    fn cylindrical_coordinates() {
        // Axis through (1,0,0) along +z: (r, z) of (1,0,0) is (0,0) and of
        // (2,0,5) is (1,5).
        let (r, z) = cylindrical([1.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
        assert_close(r, 0.0, 0.0);
        assert_close(z, 0.0, 0.0);
        let (r, z) = cylindrical([2.0, 0.0, 5.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
        assert_close(r, 1.0, 0.0);
        assert_close(z, 5.0, 0.0);
    }
}
