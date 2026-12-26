//! A Newton solver with numerically-computed Jacobian.
//!
//! The solver takes a residual function `F(x)` and an initial guess, computes
//! the Jacobian by finite differences with the exact TESPy step size
//! ([`steps::DH`]), solves the linear system `J · dx = -F` by Gaussian
//! elimination with partial pivoting (pure `std`, no external linear-algebra
//! crate — crates.io is network-blocked in this environment), and iterates
//! until convergence.
//!
//! This is the engine behind the Phase-1 vertical slice. The full TESPy solver
//! wraps it with structural decomposition and three-level starting; here the
//! solver is self-contained and deterministic.

use super::steps;
/// Outcome of a Newton solve.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NewtonOutcome {
    /// Whether the solve converged.
    pub converged: bool,
    /// Number of iterations performed.
    pub iterations: usize,
    /// Final residual norm (L∞).
    pub residual_norm: f64,
}

/// Solve `F(x) = 0` by Newton iteration.
///
/// Parameters:
/// - `x0`: initial guess (mutated in place on success).
/// - `f`: residual function returning a `Vec<f64>` of length `n`.
/// - `tol`: convergence tolerance on the max residual.
/// - `max_iter`: maximum number of iterations.
///
/// Returns the [`NewtonOutcome`].
pub fn newton_solve(
    x0: &mut [f64],
    mut f: impl FnMut(&[f64]) -> Vec<f64>,
    tol: f64,
    max_iter: usize,
) -> NewtonOutcome {
    let n = x0.len();
    let mut x = x0.to_vec();
    let mut fval = f(&x);

    for iter in 0..max_iter {
        // Convergence check: max |F|.
        let residual_norm = fval.iter().fold(0.0f64, |acc, v| acc.max(v.abs()));
        if residual_norm <= tol {
            x0.copy_from_slice(&x);
            return NewtonOutcome {
                converged: true,
                iterations: iter,
                residual_norm,
            };
        }

        // Build Jacobian J (n×n) by finite differences.
        let mut j = vec![vec![0.0f64; n]; n];
        for j_col in 0..n {
            let h = steps::DH * (1.0 + x[j_col].abs());
            // Perturb, evaluate, restore.
            let x_orig = x[j_col];
            x[j_col] = x_orig + h;
            let f_pert = f(&x);
            x[j_col] = x_orig;
            for i in 0..n {
                j[i][j_col] = (f_pert[i] - fval[i]) / h;
            }
        }

        // Solve J · dx = -fval for dx.
        let dx = match solve_linear(&j, &fval.iter().map(|v| -v).collect::<Vec<_>>()) {
            Some(dx) => dx,
            None => {
                // Singular Jacobian: cannot make progress. Stop.
                x0.copy_from_slice(&x);
                let final_norm =
                    fval.iter().fold(0.0f64, |acc, v| acc.max(v.abs()));
                return NewtonOutcome {
                    converged: false,
                    iterations: iter,
                    residual_norm: final_norm,
                };
            }
        };
        for k in 0..n {
            x[k] += dx[k];
        }

        fval = f(&x);

        // Line search / damping: if the residual grew, halve the step and
        // retry (simple backtracking).
        let new_norm = fval.iter().fold(0.0f64, |acc, v| acc.max(v.abs()));
        if new_norm > residual_norm * 1.5 && iter < max_iter - 1 {
            // Undo and take a smaller step.
            for k in 0..n {
                x[k] -= dx[k] * 0.5;
            }
            fval = f(&x);
        }
    }

    let final_norm = fval.iter().fold(0.0f64, |acc, v| acc.max(v.abs()));
    NewtonOutcome {
        converged: false,
        iterations: max_iter,
        residual_norm: final_norm,
    }
}

/// Solve the linear system `A · x = b` by Gaussian elimination with partial
/// pivoting. Pure `std`; returns `None` if the matrix is singular.
pub fn solve_linear(a: &[Vec<f64>], b: &[f64]) -> Option<Vec<f64>> {
    let n = b.len();
    if a.len() != n || a.iter().any(|row| row.len() != n) {
        return None;
    }
    // Work on an augmented copy.
    let mut m: Vec<Vec<f64>> = a.iter().cloned().collect();
    for i in 0..n {
        m[i].push(b[i]);
    }

    for col in 0..n {
        // Partial pivot: find the row with the largest |value| in this column.
        let mut pivot = col;
        let mut max_val = m[col][col].abs();
        for r in col + 1..n {
            if m[r][col].abs() > max_val {
                max_val = m[r][col].abs();
                pivot = r;
            }
        }
        if max_val < 1e-14 {
            return None;
        }
        m.swap(col, pivot);

        // Eliminate below.
        for r in col + 1..n {
            let factor = m[r][col] / m[col][col];
            for c in col..=n {
                m[r][c] -= factor * m[col][c];
            }
        }
    }

    // Back substitution.
    let mut x = vec![0.0f64; n];
    for i in (0..n).rev() {
        let mut sum = m[i][n];
        for c in i + 1..n {
            sum -= m[i][c] * x[c];
        }
        x[i] = sum / m[i][i];
    }
    Some(x)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn solve_linear_identity() {
        let a = vec![
            vec![2.0, 1.0],
            vec![1.0, 3.0],
        ];
        let b = vec![5.0, 10.0];
        let x = solve_linear(&a, &b).unwrap();
        assert!((x[0] - 1.0).abs() < 1e-9);
        assert!((x[1] - 3.0).abs() < 1e-9);
    }

    #[test]
    fn newton_converges_quadratic() {
        // Solve F(x) = x^2 - 4 = 0 with x0 = 3.
        let mut x0 = vec![3.0f64];
        let out = newton_solve(&mut x0, |x| vec![x[0] * x[0] - 4.0], 1e-12, 50);
        assert!(out.converged);
        assert!((x0[0] - 2.0).abs() < 1e-8 || (x0[0] + 2.0).abs() < 1e-8);
    }

    #[test]
    fn newton_linear_system() {
        // Solve x + y = 3, 2x - y = 0 -> x=1, y=2.
        let mut x0 = vec![0.0f64, 0.0f64];
        let out = newton_solve(&mut x0, |x| {
            vec![x[0] + x[1] - 3.0, 2.0 * x[0] - x[1]]
        }, 1e-12, 50);
        assert!(out.converged);
        assert!((x0[0] - 1.0).abs() < 1e-8);
        assert!((x0[1] - 2.0).abs() < 1e-8);
    }
}
