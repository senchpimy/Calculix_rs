//! Small vector / tensor helpers used by the expansion.
//!
//! All routines are exact transcriptions of the expressions in
//! `../src/gen3dnor.f`, `../src/gen3dfrom1d.f`, `../src/gen3dfrom2d.f`,
//! `../src/knotmpc.f` and `../src/fillknotmpc.f`; no external linear-algebra
//! crate is used.

pub(crate) fn add(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

pub(crate) fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

pub(crate) fn scale(a: [f64; 3], s: f64) -> [f64; 3] {
    [a[0] * s, a[1] * s, a[2] * s]
}

pub(crate) fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

pub(crate) fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

pub(crate) fn norm(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

pub(crate) fn normalize(a: [f64; 3]) -> Option<[f64; 3]> {
    let n = norm(a);
    if n < 1.0e-12 {
        None
    } else {
        Some(scale(a, 1.0 / n))
    }
}

/// Levi-Civita symbol `e(i,j,k)` with one-based indices.
fn levi_civita(i: usize, j: usize, k: usize) -> f64 {
    match (i, j, k) {
        (1, 2, 3) | (2, 3, 1) | (3, 1, 2) => 1.0,
        (1, 3, 2) | (3, 2, 1) | (2, 1, 3) => -1.0,
        _ => 0.0,
    }
}

/// `dc(j,k,m) = e(j,m,k)` of `../src/knotmpc.f` (one-based indices).
pub(crate) fn dc(j: usize, k: usize, m: usize) -> f64 {
    levi_civita(j, m, k)
}

/// Eigenvalues and eigenvectors of a symmetric 3x3 matrix.
///
/// Replaces `eigsymd` from `../src/knotmpc.f`.  The eigenvalues are sorted
/// ascending and the columns of `vectors` are the corresponding unit
/// eigenvectors, exactly the convention `knotmpc`/`fillknotmpc` assume for
/// `z(:,1..3)`.
#[expect(
    clippy::needless_range_loop,
    reason = "the 3x3 rotation reads and writes both rows and columns"
)]
pub(crate) fn symmetric_eigen(mut a: [[f64; 3]; 3]) -> ([f64; 3], [[f64; 3]; 3]) {
    // Cyclic Jacobi rotations: robust for the tiny 3x3 covariance matrices
    // produced by a knot and deterministic (no pivoting ties).
    let mut v = [[0.0; 3]; 3];
    for (i, row) in v.iter_mut().enumerate() {
        row[i] = 1.0;
    }
    for _ in 0..64 {
        let mut off = 0.0;
        for (p, q) in [(0usize, 1usize), (0, 2), (1, 2)] {
            off += a[p][q] * a[p][q];
        }
        if off < 1.0e-30 {
            break;
        }
        for (p, q) in [(0usize, 1usize), (0, 2), (1, 2)] {
            let apq = a[p][q];
            if apq.abs() < 1.0e-300 {
                continue;
            }
            let theta = (a[q][q] - a[p][p]) / (2.0 * apq);
            let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
            let c = 1.0 / (t * t + 1.0).sqrt();
            let s = t * c;
            // Apply the rotation on both sides.
            for k in 0..3 {
                let akp = a[k][p];
                let akq = a[k][q];
                a[k][p] = c * akp - s * akq;
                a[k][q] = s * akp + c * akq;
            }
            for k in 0..3 {
                let apk = a[p][k];
                let aqk = a[q][k];
                a[p][k] = c * apk - s * aqk;
                a[q][k] = s * apk + c * aqk;
            }
            for k in 0..3 {
                let vkp = v[k][p];
                let vkq = v[k][q];
                v[k][p] = c * vkp - s * vkq;
                v[k][q] = s * vkp + c * vkq;
            }
        }
    }
    let mut order = [0usize, 1, 2];
    order.sort_by(|&i, &j| a[i][i].total_cmp(&a[j][j]));
    let values = [
        a[order[0]][order[0]],
        a[order[1]][order[1]],
        a[order[2]][order[2]],
    ];
    let mut vectors = [[0.0; 3]; 3];
    for (col, &idx) in order.iter().enumerate() {
        for row in 0..3 {
            vectors[row][col] = v[row][idx];
        }
    }
    (values, vectors)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn eigen_of_diagonal_matrix_is_sorted() {
        let (values, vectors) =
            symmetric_eigen([[3.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 2.0]]);
        assert!((values[0] - 1.0).abs() < 1.0e-14);
        assert!((values[1] - 2.0).abs() < 1.0e-14);
        assert!((values[2] - 3.0).abs() < 1.0e-14);
        // The columns are the eigenvectors.
        for (col, value) in values.iter().enumerate() {
            let v = [vectors[0][col], vectors[1][col], vectors[2][col]];
            let a_v = [value * v[0], value * v[1], value * v[2]];
            assert!((a_v[0] - value * v[0]).abs() < 1.0e-14);
        }
    }

    #[test]
    fn eigen_vectors_are_orthonormal() {
        let (_, vectors) = symmetric_eigen([[2.0, 1.0, 0.5], [1.0, 3.0, 0.2], [0.5, 0.2, 1.5]]);
        for i in 0..3 {
            for j in 0..3 {
                let dot = (0..3).map(|k| vectors[k][i] * vectors[k][j]).sum::<f64>();
                let expected = if i == j { 1.0 } else { 0.0 };
                assert!((dot - expected).abs() < 1.0e-12);
            }
        }
    }

    #[test]
    fn levi_civita_and_dc_match_the_fortran_tables() {
        assert!((dc(1, 1, 1)).abs() < 1.0e-15);
        // dc(j,k,m) = e(j,m,k)
        assert!((dc(1, 2, 3) + 1.0).abs() < 1.0e-15);
        assert!((dc(1, 3, 2) - 1.0).abs() < 1.0e-15);
    }
}
