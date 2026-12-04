//! The little dense linear algebra a square-root estimator of a dozen parameters needs:
//! Householder and Givens triangularisation, triangular solves. Matrices are `Vec<Vec<f64>>`, row-major.

pub type Mat = Vec<Vec<f64>>;

/// Householder triangularisation of the augmented `m x (n + 1)` matrix `[A | b]`, `m >= n`.
/// Returns `R` (`n x n`, upper triangular) and `z` (the first `n` entries of `Q^T b`): the least
/// squares solution of `A x = b` is `R x = z`, and `R^T R = A^T A`.
pub fn qr(mut a: Mat, n: usize) -> (Mat, Vec<f64>) {
    let m = a.len();
    for k in 0..n {
        let norm = (k..m).map(|i| a[i][k] * a[i][k]).sum::<f64>().sqrt();
        if norm == 0.0 {
            continue;
        }
        let alpha = -norm.copysign(a[k][k]);
        let mut v: Vec<f64> = (k..m).map(|i| a[i][k]).collect();
        v[0] -= alpha;
        let beta: f64 = v.iter().map(|x| x * x).sum();
        for j in k..=n {
            let s = 2.0 * v.iter().zip(k..m).map(|(x, i)| x * a[i][j]).sum::<f64>() / beta;
            for (x, i) in v.iter().zip(k..m) {
                a[i][j] -= s * x;
            }
        }
    }
    a.truncate(n);
    let z = a.iter().map(|row| row[n]).collect();
    for (i, row) in a.iter_mut().enumerate() {
        row.truncate(n);
        row[..i].fill(0.0);
    }
    (a, z)
}

/// Fold one more equation `h . x = y` into the triangular system `R x = z` by Givens rotations
/// (the measurement update of a square-root information filter).
pub fn fold(r: &mut Mat, z: &mut [f64], mut h: Vec<f64>, mut y: f64) {
    for j in 0..h.len() {
        if h[j] == 0.0 {
            continue;
        }
        let d = r[j][j].hypot(h[j]);
        let (c, s) = (r[j][j] / d, h[j] / d);
        for k in j..h.len() {
            (r[j][k], h[k]) = (c * r[j][k] + s * h[k], c * h[k] - s * r[j][k]);
        }
        (z[j], y) = (c * z[j] + s * y, c * y - s * z[j]);
    }
}

/// Solve `R x = z` for upper-triangular `R`.
pub fn solve_upper(r: &Mat, z: &[f64]) -> Vec<f64> {
    let n = z.len();
    let mut x = vec![0.0; n];
    for i in (0..n).rev() {
        x[i] = (z[i] - (i + 1..n).map(|k| r[i][k] * x[k]).sum::<f64>()) / r[i][i];
    }
    x
}

/// Solve `R^T w = b` for upper-triangular `R`. With `b` a row of a mapping matrix, `w . w` is the
/// variance of the mapped quantity, `(R^T R)^-1` never formed: no cancellation however thin the
/// error ellipsoid.
pub fn solve_transposed(r: &Mat, b: &[f64]) -> Vec<f64> {
    let mut w = vec![0.0; b.len()];
    for i in 0..b.len() {
        w[i] = (b[i] - (0..i).map(|k| r[k][i] * w[k]).sum::<f64>()) / r[i][i];
    }
    w
}

/// `(R^T R)^-1 = R^-1 R^-T` for upper-triangular `R`: the covariance of a square-root information matrix.
pub fn covariance(r: &Mat) -> Mat {
    let n = r.len();
    // columns of R^-1, one unit vector at a time
    let cols: Vec<Vec<f64>> = (0..n)
        .map(|j| {
            let mut e = vec![0.0; n];
            e[j] = 1.0;
            solve_upper(r, &e)
        })
        .collect();
    let mut p = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in 0..n {
            p[i][j] = (0..n).map(|k| cols[k][i] * cols[k][j]).sum();
        }
    }
    p
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn batch_and_row_by_row_agree_and_solve_least_squares() {
        // 40 equations in 5 unknowns with columns of very different size
        let (m, n) = (40, 5);
        let mut a = vec![vec![0.0; n + 1]; m];
        // each unknown contributes about as much to the right-hand side, whatever the size of its column
        let truth = [3.0e6, -1.0e3, 2.0, 0.5e-3, -7.0e-6];
        for (i, row) in a.iter_mut().enumerate() {
            for (j, x) in row.iter_mut().take(n).enumerate() {
                // a different frequency per column: phases alone would span two dimensions
                *x = (i as f64 * (j + 1) as f64 * 0.731 + j as f64).sin() * 10f64.powi(3 * j as i32 - 6);
            }
            row[n] = (0..n).map(|j| row[j] * truth[j]).sum();
        }
        let (r, z) = qr(a.clone(), n);
        let x = solve_upper(&r, &z);
        for j in 0..n {
            assert!((x[j] / truth[j] - 1.0).abs() < 1e-9, "{x:?}");
        }
        // the same rows folded in one at a time, starting from the first n by Householder
        let (mut rs, mut zs) = qr(a[..n].to_vec(), n);
        for row in &a[n..] {
            fold(&mut rs, &mut zs, row[..n].to_vec(), row[n]);
        }
        let xs = solve_upper(&rs, &zs);
        let (p, ps) = (covariance(&r), covariance(&rs));
        for j in 0..n {
            assert!((xs[j] / x[j] - 1.0).abs() < 1e-9);
            assert!((ps[j][j] / p[j][j] - 1.0).abs() < 1e-9);
            // the variance of one parameter, without forming the covariance
            let mut e = vec![0.0; n];
            e[j] = 1.0;
            let w = solve_transposed(&r, &e);
            assert!((w.iter().map(|x| x * x).sum::<f64>() / p[j][j] - 1.0).abs() < 1e-9);
        }
    }
}
