//! Sparse matrix (`nalgebra-sparse` CSR/COO interop), sparse linear solver,
//! and analytic-Jacobian Newton solver.
//!
//! Uses row-major [`BTreeMap`] adjacency storage for direct sparse Gaussian
//! elimination and converts seamlessly to/from `nalgebra_sparse::CsrMatrix` for
//! matrix–vector products and external sparse linear algebra interop.

use std::collections::BTreeMap;
use std::ops::Bound;

use super::newton::NewtonOutcome;

/// Sparse matrix stored as row-major sorted column maps.
///
/// Zero entries are omitted so storage and arithmetic scale with the number of
/// non-zero entries (`nnz`).
#[derive(Debug, Clone, PartialEq)]
pub struct SparseMatrix {
    /// Number of rows.
    pub rows: usize,
    /// Number of columns.
    pub cols: usize,
    /// Non-zero entries per row: `row -> (col -> val)`.
    rows_data: Vec<BTreeMap<usize, f64>>,
}

impl SparseMatrix {
    /// Create an empty `rows × cols` sparse matrix.
    pub fn new(rows: usize, cols: usize) -> Self {
        Self {
            rows,
            cols,
            rows_data: vec![BTreeMap::new(); rows],
        }
    }

    /// Insert (or overwrite) entry `(row, col)` with `val`.
    ///
    /// Inserting `0.0` removes any existing entry at `(row, col)` so zeros are
    /// never stored.
    pub fn insert(&mut self, row: usize, col: usize, val: f64) {
        assert!(row < self.rows, "row index {row} out of bounds for {} rows", self.rows);
        assert!(col < self.cols, "col index {col} out of bounds for {} cols", self.cols);
        if val == 0.0 {
            self.rows_data[row].remove(&col);
        } else {
            self.rows_data[row].insert(col, val);
        }
    }

    /// Construct a [`SparseMatrix`] from a dense row-major matrix, dropping zeros.
    pub fn from_dense(a: &[Vec<f64>]) -> Self {
        let rows = a.len();
        let cols = if rows == 0 { 0 } else { a[0].len() };
        let mut m = Self::new(rows, cols);
        for (r, row) in a.iter().enumerate() {
            assert_eq!(
                row.len(),
                cols,
                "ragged dense matrix: row {r} has {} cols, expected {cols}",
                row.len()
            );
            for (c, &val) in row.iter().enumerate() {
                if val != 0.0 {
                    m.rows_data[r].insert(c, val);
                }
            }
        }
        m
    }

    /// Number of stored non-zero entries.
    pub fn nnz(&self) -> usize {
        self.rows_data.iter().map(BTreeMap::len).sum()
    }

    /// Return the value at `(row, col)`, or `0.0` if absent.
    pub fn get(&self, row: usize, col: usize) -> f64 {
        assert!(row < self.rows, "row index {row} out of bounds for {} rows", self.rows);
        assert!(col < self.cols, "col index {col} out of bounds for {} cols", self.cols);
        self.rows_data[row].get(&col).copied().unwrap_or(0.0)
    }

    /// Compute the sparse matrix–vector product `y = A · x` using
    /// `nalgebra_sparse::CsrMatrix`.
    pub fn matvec(&self, x: &[f64]) -> Vec<f64> {
        assert_eq!(
            x.len(),
            self.cols,
            "matvec dimension mismatch: matrix has {} cols, vector has len {}",
            self.cols,
            x.len()
        );
        let csr = self.to_nalgebra_csr();
        let x_vec = nalgebra::DVector::from_row_slice(x);
        let y_vec = &csr * &x_vec;
        y_vec.as_slice().to_vec()
    }

    /// Convert into a `nalgebra_sparse::CsrMatrix<f64>`.
    pub fn to_nalgebra_csr(&self) -> nalgebra_sparse::CsrMatrix<f64> {
        let mut coo = nalgebra_sparse::CooMatrix::new(self.rows, self.cols);
        for (r, row) in self.rows_data.iter().enumerate() {
            for (&c, &val) in row {
                coo.push(r, c, val);
            }
        }
        nalgebra_sparse::CsrMatrix::from(&coo)
    }

    /// Construct from a `nalgebra_sparse::CsrMatrix<f64>`.
    pub fn from_nalgebra_csr(csr: &nalgebra_sparse::CsrMatrix<f64>) -> Self {
        let mut out = SparseMatrix::new(csr.nrows(), csr.ncols());
        for (r, c, &v) in csr.triplet_iter() {
            out.insert(r, c, v);
        }
        out
    }

    /// Convert this sparse matrix to a dense row-major matrix.
    pub fn to_dense(&self) -> Vec<Vec<f64>> {
        let mut dense = vec![vec![0.0f64; self.cols]; self.rows];
        for (r, row) in self.rows_data.iter().enumerate() {
            for (&c, &val) in row {
                dense[r][c] = val;
            }
        }
        dense
    }

    /// Solve the linear system `A · x = rhs` by sparse Gaussian elimination with
    /// partial pivoting.
    ///
    /// Operates directly on the per-row [`BTreeMap`] storage so zero entries are
    /// never stored or multiplied during elimination or back substitution.
    /// Returns `None` if dimensions mismatch or the matrix is singular.
    pub fn solve_sparse(&self, rhs: &[f64]) -> Option<Vec<f64>> {
        let n = rhs.len();
        if self.rows != n || self.cols != n {
            return None;
        }
        if n == 0 {
            return Some(Vec::new());
        }

        let mut a = self.rows_data.clone();
        let mut b = rhs.to_vec();

        for col in 0..n {
            // Partial pivoting: select the row in col..n with largest |a[r][col]|.
            let mut pivot = col;
            let mut max_val = a[col].get(&col).copied().unwrap_or(0.0).abs();
            for (r, row) in a.iter().enumerate().skip(col + 1) {
                if let Some(&val) = row.get(&col) {
                    let av = val.abs();
                    if av > max_val {
                        max_val = av;
                        pivot = r;
                    }
                }
            }
            if max_val < 1e-14 || max_val.is_nan() {
                return None;
            }
            if pivot != col {
                a.swap(col, pivot);
                b.swap(col, pivot);
            }

            let pivot_val = a[col].get(&col).copied()?;
            let pivot_entries: Vec<(usize, f64)> = a[col]
                .range((Bound::Excluded(col), Bound::Unbounded))
                .map(|(&c, &v)| (c, v))
                .collect();
            let pivot_b = b[col];

            // Eliminate below using only non-zero entries of row `r` and pivot row.
            for r in col + 1..n {
                let Some(row_col_val) = a[r].remove(&col) else {
                    continue;
                };
                if row_col_val == 0.0 {
                    continue;
                }
                let factor = row_col_val / pivot_val;
                for &(c, pv) in &pivot_entries {
                    let new_val = a[r].get(&c).copied().unwrap_or(0.0) - factor * pv;
                    if new_val == 0.0 {
                        a[r].remove(&c);
                    } else {
                        a[r].insert(c, new_val);
                    }
                }
                b[r] -= factor * pivot_b;
            }
        }

        // Sparse back substitution.
        let mut x = vec![0.0f64; n];
        for i in (0..n).rev() {
            let diag = a[i].get(&i).copied()?;
            let mut sum = b[i];
            for (&c, &v) in a[i].range((Bound::Excluded(i), Bound::Unbounded)) {
                sum -= v * x[c];
            }
            x[i] = sum / diag;
        }
        Some(x)
    }

    /// Scale columns in place: `A[:, j] *= scales[j]`.
    fn scale_columns(&mut self, scales: &[f64]) {
        for row in &mut self.rows_data {
            for (&col, val) in row.iter_mut() {
                *val *= scales[col];
            }
        }
    }
}

/// Solve `F(x) = 0` by Newton iteration using an analytic sparse Jacobian.
///
/// Mirrors [`super::newton::newton_solve`] with variable scaling and
/// backtracking line search, but uses `jac(x)` and [`SparseMatrix::solve_sparse`]
/// instead of finite-difference dense Jacobians.
pub fn newton_solve_with_jac(
    x0: &mut [f64],
    mut f: impl FnMut(&[f64]) -> Vec<f64>,
    mut jac: impl FnMut(&[f64]) -> SparseMatrix,
    tol: f64,
    max_iter: usize,
) -> NewtonOutcome {
    let n = x0.len();
    let mut x = x0.to_vec();
    let mut fval = f(&x);
    if fval.len() != n {
        return NewtonOutcome {
            converged: false,
            iterations: 0,
            residual_norm: residual_norm(&fval),
            singular: true,
        };
    }

    let mut best_x = x.clone();
    let mut best_norm = residual_norm(&fval);

    for iter in 0..max_iter {
        let norm = residual_norm(&fval);
        if !norm.is_nan() && norm <= tol {
            x0.copy_from_slice(&x);
            return NewtonOutcome {
                converged: true,
                iterations: iter,
                residual_norm: norm,
                singular: false,
            };
        }
        if norm < best_norm || best_norm.is_nan() {
            best_x = x.clone();
            best_norm = norm;
        }

        // Variable scaling keeps mixed-scale systems well-conditioned.
        let scales: Vec<f64> = x.iter().map(|v| v.abs().max(1.0)).collect();

        // Build column-scaled analytic sparse Jacobian J_s where
        // J_s[i, j] = (∂F_i / ∂x_j) * scales[j].
        let mut j = jac(&x);
        if j.rows != n || j.cols != n {
            x.copy_from_slice(&best_x);
            return NewtonOutcome {
                converged: false,
                iterations: iter,
                residual_norm: best_norm,
                singular: true,
            };
        }
        j.scale_columns(&scales);

        let rhs: Vec<f64> = fval.iter().map(|v| -v).collect();
        let dy = match j.solve_sparse(&rhs) {
            Some(dy) => dy,
            None => {
                x.copy_from_slice(&best_x);
                fval = f(&x);
                return NewtonOutcome {
                    converged: false,
                    iterations: iter,
                    residual_norm: residual_norm(&fval),
                    singular: true,
                };
            }
        };

        // Unscale step: dx[k] = dy[k] * scales[k].
        let step_dx: Vec<f64> = dy.iter().zip(scales.iter()).map(|(d, s)| d * s).collect();

        // Backtracking line search.
        let mut alpha = 1.0;
        let mut accepted = false;
        let mut attempts = 0;
        while attempts < 8 {
            for k in 0..n {
                x[k] = best_x[k] + alpha * step_dx[k];
            }
            fval = f(&x);
            if fval.len() != n {
                x.copy_from_slice(&best_x);
                return NewtonOutcome {
                    converged: false,
                    iterations: iter,
                    residual_norm: best_norm,
                    singular: true,
                };
            }
            let new_norm = residual_norm(&fval);
            if !new_norm.is_nan() && (best_norm.is_nan() || new_norm < best_norm * 1.05) {
                accepted = true;
                break;
            }
            alpha *= 0.5;
            attempts += 1;
        }

        if !accepted {
            alpha = 0.25;
            for k in 0..n {
                x[k] = best_x[k] + alpha * step_dx[k];
            }
            fval = f(&x);
            if fval.len() != n {
                x.copy_from_slice(&best_x);
                return NewtonOutcome {
                    converged: false,
                    iterations: iter,
                    residual_norm: best_norm,
                    singular: true,
                };
            }
            let new_norm = residual_norm(&fval);
            if new_norm.is_nan() || (best_norm.is_finite() && new_norm > best_norm) {
                x.copy_from_slice(&best_x);
                fval = f(&x);
                return NewtonOutcome {
                    converged: false,
                    iterations: iter,
                    residual_norm: residual_norm(&fval),
                    singular: false,
                };
            }
        }

        let cur_norm = residual_norm(&fval);
        if !cur_norm.is_nan() && cur_norm < best_norm {
            best_x = x.clone();
            best_norm = cur_norm;
        }
    }

    x.copy_from_slice(&best_x);
    NewtonOutcome {
        converged: false,
        iterations: max_iter,
        residual_norm: residual_norm(&fval),
        singular: false,
    }
}

/// L∞ residual norm, propagating `NaN`.
fn residual_norm(fval: &[f64]) -> f64 {
    fval.iter().fold(0.0f64, |acc, v| {
        let av = v.abs();
        if av.is_nan() || acc.is_nan() {
            f64::NAN
        } else {
            acc.max(av)
        }
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sparse_from_dense_to_dense_nnz_and_matvec() {
        let dense = vec![
            vec![2.0, 0.0, 3.0],
            vec![0.0, 0.0, 0.0],
            vec![-1.0, 4.0, 0.0],
        ];
        let mut s = SparseMatrix::from_dense(&dense);
        assert_eq!(s.nnz(), 4);
        assert_eq!(s.get(0, 0), 2.0);
        assert_eq!(s.get(0, 1), 0.0);
        assert_eq!(s.get(2, 0), -1.0);
        assert_eq!(s.to_dense(), dense);

        let x = vec![1.0, 2.0, 3.0];
        let y = s.matvec(&x);
        assert_eq!(y, vec![11.0, 0.0, 7.0]);

        // Inserting 0.0 removes the stored entry.
        s.insert(0, 2, 0.0);
        assert_eq!(s.nnz(), 3);
        assert_eq!(s.get(0, 2), 0.0);
    }

    #[test]
    fn solve_sparse_tridiagonal_10x10() {
        let n = 10;
        let mut a = SparseMatrix::new(n, n);
        for i in 0..n {
            a.insert(i, i, 4.0);
            if i > 0 {
                a.insert(i, i - 1, -1.0);
            }
            if i + 1 < n {
                a.insert(i, i + 1, -1.0);
            }
        }
        assert_eq!(a.nnz(), 3 * n - 2);

        let x_true: Vec<f64> = (1..=n).map(|i| i as f64).collect();
        let rhs = a.matvec(&x_true);

        let x_sol = a.solve_sparse(&rhs).expect("tridiagonal solve succeeds");
        for (got, expected) in x_sol.iter().zip(x_true.iter()) {
            assert!((got - expected).abs() < 1e-11, "got {got}, expected {expected}");
        }
    }

    #[test]
    fn newton_solve_with_jac_nonlinear_coupled() {
        // Coupled nonlinear system:
        //   F0(x, y) = x^2 + y^2 - 5 = 0
        //   F1(x, y) = x^2 - y   - 0 = 0  (i.e. y = x^2)
        // Positive root: y = (-1 + sqrt(21)) / 2, x = sqrt(y).
        let mut x0 = vec![1.0f64, 1.0f64];
        let out = newton_solve_with_jac(
            &mut x0,
            |x| vec![x[0] * x[0] + x[1] * x[1] - 5.0, x[0] * x[0] - x[1]],
            |x| {
                let mut j = SparseMatrix::new(2, 2);
                j.insert(0, 0, 2.0 * x[0]);
                j.insert(0, 1, 2.0 * x[1]);
                j.insert(1, 0, 2.0 * x[0]);
                j.insert(1, 1, -1.0);
                j
            },
            1e-12,
            20,
        );
        assert!(out.converged);
        assert!(!out.singular);
        assert!(out.iterations <= 10);
        assert!(out.residual_norm <= 1e-12);

        let expected_y = (-1.0 + 21.0f64.sqrt()) * 0.5;
        let expected_x = expected_y.sqrt();
        assert!((x0[0] - expected_x).abs() < 1e-11);
        assert!((x0[1] - expected_y).abs() < 1e-11);
    }
}
