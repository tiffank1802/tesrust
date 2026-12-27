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
    /// Whether the solve failed due to a singular Jacobian (both exact LU and
    /// Levenberg–Marquardt damped rescue failed) or non-square residual shape.
    pub singular: bool,
}

/// Escalating damping parameters tried by the Levenberg–Marquardt rescue.
const LM_LAMBDAS: [f64; 6] = [1e-8, 1e-6, 1e-4, 1e-2, 1.0, 1e2];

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
    if fval.len() != n {
        return NewtonOutcome {
            converged: false,
            iterations: 0,
            residual_norm: residual_norm(&fval),
            singular: true,
        };
    }
    // Track the best (lowest-norm) state seen, for oscillation rescue.
    let mut best_x = x.clone();
    let mut best_norm = residual_norm(&fval);

    for iter in 0..max_iter {
        // Convergence check: max |F|, propagating NaN (a NaN residual means
        // the state is not usable and must not count as converged).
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
        // Keep the best state seen so far.
        if norm < best_norm || best_norm.is_nan() {
            best_x = x.clone();
            best_norm = norm;
        }

        // Variable scaling: keeps mixed-scale systems (e.g. pressures ~1e6 Pa,
        // mass flows ~0.05 kg/s, efficiencies ~0.8) well-conditioned.
        let scales: Vec<f64> = x.iter().map(|v| v.abs().max(1.0)).collect();

        // Build column-scaled Jacobian J_s (n×n) by finite differences, where
        // J_s[i][j] = (∂F_i / ∂x_j) * scales[j].
        let mut j = vec![vec![0.0f64; n]; n];
        for j_col in 0..n {
            let h = steps::DH * (1.0 + x[j_col].abs());
            // Perturb, evaluate, restore.
            let x_orig = x[j_col];
            x[j_col] = x_orig + h;
            let f_pert = f(&x);
            x[j_col] = x_orig;
            if f_pert.len() != n {
                x.copy_from_slice(&best_x);
                return NewtonOutcome {
                    converged: false,
                    iterations: iter,
                    residual_norm: best_norm,
                    singular: true,
                };
            }
            let scale = scales[j_col];
            for i in 0..n {
                j[i][j_col] = ((f_pert[i] - fval[i]) / h) * scale;
            }
        }

        // Solve J_s · dy = -fval for the scaled step dy, falling back to
        // Levenberg–Marquardt damped rescue if the Jacobian is singular.
        let rhs: Vec<f64> = fval.iter().map(|v| -v).collect();
        let dy = match solve_linear(&j, &rhs) {
            Some(dy) => dy,
            None => {
                let mut rescued = None;
                for &lambda in &LM_LAMBDAS {
                    if let Some(candidate) = solve_damped(&j, &rhs, lambda) {
                        rescued = Some(candidate);
                        break;
                    }
                }
                match rescued {
                    Some(dy) => dy,
                    None => {
                        // Singular Jacobian and LM rescue failed: fall back to
                        // the best state seen and stop.
                        x.copy_from_slice(&best_x);
                        fval = f(&x);
                        return NewtonOutcome {
                            converged: false,
                            iterations: iter,
                            residual_norm: residual_norm(&fval),
                            singular: true,
                        };
                    }
                }
            }
        };

        // Unscale step: dx[k] = dy[k] * scales[k].
        let step_dx: Vec<f64> = dy.iter().zip(scales.iter()).map(|(d, s)| d * s).collect();

        // Line search with backtracking: try full step, then reduce until the
        // residual norm decreases (or a floor is reached).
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
            // No improvement: oscillation damping — take a smaller step from
            // the best state and continue; if still stuck, stop.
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
                // Stuck: restore best and stop.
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

    // Restore the best state found.
    x.copy_from_slice(&best_x);
    NewtonOutcome {
        converged: false,
        iterations: max_iter,
        residual_norm: residual_norm(&fval),
        singular: false,
    }
}

/// Levenberg–Marquardt damped least-squares step: solve
/// `(J^T J + lambda * diag(J^T J)) · dx = J^T · rhs`.
///
/// For any zero diagonal entry in `J^T J` (an identically zero column of `J`),
/// the damping term falls back to `lambda * 1.0` so the system remains
/// nonsingular. Returns `None` if the dimensions mismatch or the damped system
/// is still singular.
pub fn solve_damped(j: &[Vec<f64>], rhs: &[f64], lambda: f64) -> Option<Vec<f64>> {
    let m = j.len();
    if m == 0 || rhs.len() != m {
        return None;
    }
    let n = j[0].len();
    if n == 0 || j.iter().any(|row| row.len() != n) {
        return None;
    }

    let mut jtj = vec![vec![0.0f64; n]; n];
    let mut jtr = vec![0.0f64; n];
    for r in 0..m {
        for i in 0..n {
            let j_ri = j[r][i];
            jtr[i] += j_ri * rhs[r];
            for k in 0..n {
                jtj[i][k] += j_ri * j[r][k];
            }
        }
    }
    for (i, row) in jtj.iter_mut().enumerate() {
        let diag = if row[i] > 0.0 { row[i] } else { 1.0 };
        row[i] += lambda * diag;
    }
    solve_linear(&jtj, &jtr)
}

/// L∞ residual norm. Propagates NaN: if any residual is NaN the norm is NaN,
/// so a NaN state is never treated as converged.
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

/// Solve the linear system `A · x = b` by Gaussian elimination with partial
/// pivoting. Pure `std`; returns `None` if the matrix is singular.
pub fn solve_linear(a: &[Vec<f64>], b: &[f64]) -> Option<Vec<f64>> {
    let n = b.len();
    if a.len() != n || a.iter().any(|row| row.len() != n) {
        return None;
    }
    // Work on an augmented copy.
    let mut m: Vec<Vec<f64>> = a.to_vec();
    for (i, row) in m.iter_mut().enumerate() {
        row.push(b[i]);
    }

    for col in 0..n {
        // Partial pivot: find the row with the largest |value| in this column.
        let mut pivot = col;
        let mut max_val = m[col][col].abs();
        for (r, row) in m.iter().enumerate().skip(col + 1) {
            let val = row[col].abs();
            if val > max_val {
                max_val = val;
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
        for (cval, xval) in m[i][i + 1..].iter().zip(x[i + 1..].iter()) {
            sum -= cval * xval;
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
        assert!(!out.singular);
        assert!((x0[0] - 1.0).abs() < 1e-8);
        assert!((x0[1] - 2.0).abs() < 1e-8);
    }

    #[test]
    fn newton_mixed_scale_system() {
        // Mixed-scale system: pressure ~1e6 Pa, mass flow ~5e-2 kg/s.
        // Solve:
        //   (p - 1.5e6) / 1e6 + 0.1 * (m - 0.05) = 0
        //   (p - 1.5e6) / 1e6 - 2.0 * (m - 0.05) = 0
        // Solution: p = 1.5e6, m = 0.05.
        let mut x0 = vec![1.0e6f64, 0.01f64];
        let out = newton_solve(
            &mut x0,
            |x| {
                let dp = (x[0] - 1.5e6) / 1.0e6;
                let dm = x[1] - 0.05;
                vec![dp + 0.1 * dm, dp - 2.0 * dm]
            },
            1e-12,
            50,
        );
        assert!(out.converged);
        assert!(!out.singular);
        assert!((x0[0] - 1.5e6).abs() < 1e-3);
        assert!((x0[1] - 0.05).abs() < 1e-9);
    }

    #[test]
    fn newton_singular_jacobian_rescued_by_lm() {
        // Exact singular (rank-1) Jacobian: J = [[1, 1], [1, 1]].
        // solve_linear fails, so Levenberg–Marquardt damped rescue steps to a
        // solution of x + y = 3.
        let singular_j = vec![vec![1.0, 1.0], vec![1.0, 1.0]];
        let rhs = vec![3.0, 3.0];
        assert!(solve_linear(&singular_j, &rhs).is_none());
        let damped = solve_damped(&singular_j, &rhs, 1e-6).expect("LM step succeeds");
        assert!((damped[0] + damped[1] - 3.0).abs() < 1e-4);

        let mut x0 = vec![0.0f64, 0.0f64];
        let out = newton_solve(
            &mut x0,
            |x| {
                let r = x[0] + x[1] - 3.0;
                vec![r, r]
            },
            1e-10,
            50,
        );
        assert!(out.converged);
        assert!(!out.singular);
        assert!((x0[0] + x0[1] - 3.0).abs() < 1e-8);
    }

    #[test]
    fn newton_non_square_residual_returns_singular() {
        let mut x0 = vec![1.0f64, 2.0f64];
        let out = newton_solve(
            &mut x0,
            |x| vec![x[0] - 1.0, x[1] - 2.0, x[0] + x[1] - 3.0],
            1e-12,
            20,
        );
        assert!(!out.converged);
        assert!(out.singular);
        assert_eq!(out.iterations, 0);
    }
}
