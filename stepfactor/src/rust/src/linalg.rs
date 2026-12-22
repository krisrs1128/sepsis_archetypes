// Tiny dense routines for k x k and q x q systems; row-major `Vec<f64>` of side `m`.

/// Lower Cholesky factor L with A = L L'. Returns None if A is not positive definite.
pub fn cholesky(a: &[f64], m: usize) -> Option<Vec<f64>> {
    let mut l = vec![0.0; m * m];
    for i in 0..m {
        for j in 0..=i {
            let mut sum = a[i * m + j];
            for t in 0..j {
                sum -= l[i * m + t] * l[j * m + t];
            }
            if i == j {
                if sum <= 0.0 || !sum.is_finite() {
                    return None;
                }
                l[i * m + i] = sum.sqrt();
            } else {
                l[i * m + j] = sum / l[j * m + j];
            }
        }
    }
    Some(l)
}

/// Solve L z = b in place (forward substitution).
pub fn solve_lower(l: &[f64], m: usize, b: &mut [f64]) {
    for i in 0..m {
        let mut sum = b[i];
        for t in 0..i {
            sum -= l[i * m + t] * b[t];
        }
        b[i] = sum / l[i * m + i];
    }
}

/// Solve L' z = b in place (back substitution).
pub fn solve_upper_t(l: &[f64], m: usize, b: &mut [f64]) {
    for i in (0..m).rev() {
        let mut sum = b[i];
        for t in (i + 1)..m {
            sum -= l[t * m + i] * b[t];
        }
        b[i] = sum / l[i * m + i];
    }
}

/// Inverse of a positive definite matrix from its Cholesky factor.
pub fn inverse_from_chol(l: &[f64], m: usize) -> Vec<f64> {
    let mut inv = vec![0.0; m * m];
    for c in 0..m {
        let mut e = vec![0.0; m];
        e[c] = 1.0;
        solve_lower(l, m, &mut e);
        solve_upper_t(l, m, &mut e);
        for r in 0..m {
            inv[r * m + c] = e[r];
        }
    }
    inv
}

/// Draw N(mean, A^-1) given the Cholesky factor of the precision A: mean + L'^-1 z.
pub fn draw_from_precision(l: &[f64], m: usize, mean: &[f64], z: &[f64]) -> Vec<f64> {
    let mut v = z.to_vec();
    solve_upper_t(l, m, &mut v);
    v.iter().zip(mean).map(|(a, b)| a + b).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cholesky_reconstructs() {
        let a = [4.0, 2.0, 2.0, 3.0];
        let l = cholesky(&a, 2).unwrap();
        assert!((l[0] * l[0] - 4.0).abs() < 1e-12);
        assert!((l[2] * l[0] - 2.0).abs() < 1e-12);
        assert!((l[2] * l[2] + l[3] * l[3] - 3.0).abs() < 1e-12);
    }

    #[test]
    fn inverse_is_inverse() {
        let a = [4.0, 2.0, 2.0, 3.0];
        let inv = inverse_from_chol(&cholesky(&a, 2).unwrap(), 2);
        let p00 = a[0] * inv[0] + a[1] * inv[2];
        let p01 = a[0] * inv[1] + a[1] * inv[3];
        assert!((p00 - 1.0).abs() < 1e-12 && p01.abs() < 1e-12);
    }

    #[test]
    fn rejects_indefinite() {
        assert!(cholesky(&[1.0, 2.0, 2.0, 1.0], 2).is_none());
    }
}
