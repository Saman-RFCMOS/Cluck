//! Row-major dense complex and real LU factorization with partial pivoting.

use crate::complex::C64;
use thiserror::Error;

#[derive(Debug, Error)]
pub enum LinearError {
    #[error("matrix dimension mismatch: expected {expected}, got {got}")]
    DimensionMismatch { expected: usize, got: usize },
    #[error("matrix is singular or numerically rank-deficient at pivot {pivot}")]
    Singular { pivot: usize },
}

/// Complex dense LU factorization `P * A = L * U`.
pub struct ComplexLu {
    n: usize,
    lu: Vec<C64>,
    piv: Vec<usize>,
}

impl ComplexLu {
    pub fn factor(n: usize, mut a: Vec<C64>) -> Result<Self, LinearError> {
        if a.len() != n * n {
            return Err(LinearError::DimensionMismatch {
                expected: n * n,
                got: a.len(),
            });
        }
        let mut piv: Vec<usize> = (0..n).collect();

        for k in 0..n {
            // Find pivot row with largest magnitude in column k
            let mut max_row = k;
            let mut max_val = a[k * n + k].abs();
            for i in (k + 1)..n {
                let v = a[i * n + k].abs();
                if v > max_val {
                    max_val = v;
                    max_row = i;
                }
            }
            if max_val <= 1e-18 || !max_val.is_finite() {
                return Err(LinearError::Singular { pivot: k });
            }
            if max_row != k {
                piv.swap(k, max_row);
                for j in 0..n {
                    a.swap(k * n + j, max_row * n + j);
                }
            }

            let inv_piv = a[k * n + k].inv();
            let row_k_start = k * n;
            for i in (k + 1)..n {
                let row_i_start = i * n;
                let mult = a[row_i_start + k] * inv_piv;
                a[row_i_start + k] = mult;
                for j in (k + 1)..n {
                    let ukj = a[row_k_start + j];
                    a[row_i_start + j] -= mult * ukj;
                }
            }
        }

        Ok(Self { n, lu: a, piv })
    }

    /// Solve `A * x = b` in place on `b`.
    pub fn solve_vec(&self, b: &[C64]) -> Result<Vec<C64>, LinearError> {
        let n = self.n;
        if b.len() != n {
            return Err(LinearError::DimensionMismatch {
                expected: n,
                got: b.len(),
            });
        }
        let mut x = vec![C64::ZERO; n];
        for i in 0..n {
            x[i] = b[self.piv[i]];
        }

        // Forward substitution (unit lower triangle L)
        for i in 0..n {
            let row = i * n;
            let mut sum = x[i];
            for j in 0..i {
                sum -= self.lu[row + j] * x[j];
            }
            x[i] = sum;
        }

        // Back substitution (upper triangle U)
        for i in (0..n).rev() {
            let row = i * n;
            let mut sum = x[i];
            for j in (i + 1)..n {
                sum -= self.lu[row + j] * x[j];
            }
            x[i] = sum / self.lu[row + i];
        }

        Ok(x)
    }

    /// Solve `A * X = B` for multiple RHS vectors.
    pub fn solve_multi(&self, rhs_list: &[Vec<C64>]) -> Result<Vec<Vec<C64>>, LinearError> {
        rhs_list.iter().map(|b| self.solve_vec(b)).collect()
    }
}

/// Real dense LU solve for DC resistive networks (`A * x = b`).
pub fn solve_real_lu(n: usize, mut a: Vec<f64>, b: &[f64]) -> Result<Vec<f64>, LinearError> {
    if a.len() != n * n || b.len() != n {
        return Err(LinearError::DimensionMismatch {
            expected: n * n,
            got: a.len(),
        });
    }
    let mut piv: Vec<usize> = (0..n).collect();
    for k in 0..n {
        let mut max_row = k;
        let mut max_val = a[k * n + k].abs();
        for i in (k + 1)..n {
            let v = a[i * n + k].abs();
            if v > max_val {
                max_val = v;
                max_row = i;
            }
        }
        if max_val <= 1e-18 || !max_val.is_finite() {
            return Err(LinearError::Singular { pivot: k });
        }
        if max_row != k {
            piv.swap(k, max_row);
            for j in 0..n {
                a.swap(k * n + j, max_row * n + j);
            }
        }
        let inv_piv = 1.0 / a[k * n + k];
        for i in (k + 1)..n {
            let mult = a[i * n + k] * inv_piv;
            a[i * n + k] = mult;
            for j in (k + 1)..n {
                a[i * n + j] -= mult * a[k * n + j];
            }
        }
    }

    let mut x: Vec<f64> = (0..n).map(|i| b[piv[i]]).collect();
    for i in 0..n {
        let row = i * n;
        let mut sum = x[i];
        for j in 0..i {
            sum -= a[row + j] * x[j];
        }
        x[i] = sum;
    }
    for i in (0..n).rev() {
        let row = i * n;
        let mut sum = x[i];
        for j in (i + 1)..n {
            sum -= a[row + j] * x[j];
        }
        x[i] = sum / a[row + i];
    }
    Ok(x)
}

/// Invert a small `n x n` complex matrix (used strictly for port-sized `Z <-> S`, `n <= 16`).
pub fn invert_small_complex(n: usize, a: &[C64]) -> Result<Vec<C64>, LinearError> {
    let lu = ComplexLu::factor(n, a.to_vec())?;
    let mut inv = vec![C64::ZERO; n * n];
    for col in 0..n {
        let mut e = vec![C64::ZERO; n];
        e[col] = C64::ONE;
        let x = lu.solve_vec(&e)?;
        for row in 0..n {
            inv[row * n + col] = x[row];
        }
    }
    Ok(inv)
}
