//! Derivative-free box-constrained least-squares parameter fitting.
//!
//! Provides a lightweight, zero-dependency Nelder–Mead simplex optimizer
//! tailored to fitting thermodynamic network parameters against measured data.

/// A single scalar measurement with target value and relative weight.
#[derive(Debug, Clone, PartialEq)]
pub struct Measurement {
    /// Human-readable identifier for this measurement.
    pub label: String,
    /// Measured target value.
    pub target: f64,
    /// Weight applied to the residual for this measurement.
    pub weight: f64,
}

impl Measurement {
    /// Create a new measurement entry.
    pub fn new(label: impl Into<String>, target: f64, weight: f64) -> Self {
        Self {
            label: label.into(),
            target,
            weight,
        }
    }
}

/// Outcome of a [`fit_least_squares`] optimization run.
#[derive(Debug, Clone, PartialEq)]
pub struct FitResult {
    /// Best-fit parameter vector.
    pub params: Vec<f64>,
    /// Final sum of squared residuals.
    pub sse: f64,
    /// Final root-mean-square error (`sqrt(sse / n_residuals)`).
    pub rmse: f64,
    /// Number of iterations executed.
    pub iterations: usize,
    /// Whether the convergence criterion was satisfied within `max_iter`.
    pub converged: bool,
}

/// Minimize the sum of squared residuals over box constraints `[lower, upper]`
/// using a deterministic Nelder–Mead simplex search.
///
/// # Panics
///
/// Panics if `initial`, `lower`, and `upper` do not have the same length.
pub fn fit_least_squares(
    initial: &[f64],
    lower: &[f64],
    upper: &[f64],
    mut residuals: impl FnMut(&[f64]) -> Vec<f64>,
    tol: f64,
    max_iter: usize,
) -> FitResult {
    let n = initial.len();
    assert_eq!(lower.len(), n, "lower bound length must match initial");
    assert_eq!(upper.len(), n, "upper bound length must match initial");

    let clamp_vec = |v: &[f64]| -> Vec<f64> {
        v.iter()
            .enumerate()
            .map(|(i, &val)| val.clamp(lower[i], upper[i]))
            .collect()
    };

    let mut eval = |params: &[f64]| -> (f64, usize) {
        let r = residuals(params);
        let sse: f64 = r.iter().map(|ri| ri * ri).sum();
        let sse = if sse.is_finite() { sse } else { f64::INFINITY };
        (sse, r.len())
    };

    if n == 0 {
        let (sse, count) = eval(&[]);
        let rmse = if count > 0 {
            (sse / count as f64).sqrt()
        } else {
            0.0
        };
        return FitResult {
            params: Vec::new(),
            sse,
            rmse,
            iterations: 0,
            converged: true,
        };
    }

    // Build initial simplex with n + 1 vertices inside [lower, upper].
    let x0 = clamp_vec(initial);
    let mut simplex: Vec<Vec<f64>> = Vec::with_capacity(n + 1);
    let mut values: Vec<f64> = Vec::with_capacity(n + 1);

    let (f0, mut n_res) = eval(&x0);
    simplex.push(x0.clone());
    values.push(f0);

    for i in 0..n {
        let mut vertex = x0.clone();
        let span = upper[i] - lower[i];
        let step = if span.is_finite() && span > 0.0 {
            span * 0.1
        } else {
            0.1 * x0[i].abs().max(1.0)
        };
        let up = (x0[i] + step).clamp(lower[i], upper[i]);
        let candidate = if (up - x0[i]).abs() > 1e-12 {
            up
        } else {
            (x0[i] - step).clamp(lower[i], upper[i])
        };
        vertex[i] = candidate;
        let (fv, c) = eval(&vertex);
        if c > 0 {
            n_res = c;
        }
        simplex.push(vertex);
        values.push(fv);
    }

    let alpha = 1.0; // reflection
    let gamma = 2.0; // expansion
    let rho = 0.5; // contraction
    let sigma = 0.5; // shrink

    let mut converged = false;
    let mut iterations = 0;

    for iter in 0..max_iter {
        iterations = iter + 1;

        // Sort simplex vertices by ascending objective value.
        let mut order: Vec<usize> = (0..=n).collect();
        order.sort_by(|&a, &b| values[a].total_cmp(&values[b]));

        let sorted_simplex: Vec<Vec<f64>> = order.iter().map(|&idx| simplex[idx].clone()).collect();
        let sorted_values: Vec<f64> = order.iter().map(|&idx| values[idx]).collect();
        simplex = sorted_simplex;
        values = sorted_values;

        // Compute maximum parameter spread relative to best vertex.
        let mut param_spread = 0.0_f64;
        for v in &simplex[1..] {
            for j in 0..n {
                let d = (v[j] - simplex[0][j]).abs();
                if d > param_spread {
                    param_spread = d;
                }
            }
        }
        let f_spread = (values[n] - values[0]).abs();
        if param_spread < tol && f_spread < tol.max(1e-12) {
            converged = true;
            break;
        }

        // Centroid of all vertices except the worst.
        let mut centroid = vec![0.0; n];
        for v in &simplex[..n] {
            for j in 0..n {
                centroid[j] += v[j];
            }
        }
        for c in &mut centroid {
            *c /= n as f64;
        }

        // Reflection.
        let reflected: Vec<f64> = (0..n)
            .map(|j| (centroid[j] + alpha * (centroid[j] - simplex[n][j])).clamp(lower[j], upper[j]))
            .collect();
        let (f_ref, _) = eval(&reflected);

        if f_ref < values[0] {
            // Expansion.
            let expanded: Vec<f64> = (0..n)
                .map(|j| (centroid[j] + gamma * (reflected[j] - centroid[j])).clamp(lower[j], upper[j]))
                .collect();
            let (f_exp, _) = eval(&expanded);
            if f_exp < f_ref {
                simplex[n] = expanded;
                values[n] = f_exp;
            } else {
                simplex[n] = reflected;
                values[n] = f_ref;
            }
        } else if f_ref < values[n - 1] {
            simplex[n] = reflected;
            values[n] = f_ref;
        } else {
            // Contraction (outside if f_ref < f_worst, else inside).
            let contracted: Vec<f64> = if f_ref < values[n] {
                (0..n)
                    .map(|j| {
                        (centroid[j] + rho * (reflected[j] - centroid[j])).clamp(lower[j], upper[j])
                    })
                    .collect()
            } else {
                (0..n)
                    .map(|j| {
                        (centroid[j] + rho * (simplex[n][j] - centroid[j])).clamp(lower[j], upper[j])
                    })
                    .collect()
            };
            let (f_con, _) = eval(&contracted);

            if f_con < f_ref.min(values[n]) {
                simplex[n] = contracted;
                values[n] = f_con;
            } else {
                // Shrink toward the best vertex.
                let best = simplex[0].clone();
                for i in 1..=n {
                    for j in 0..n {
                        simplex[i][j] =
                            (best[j] + sigma * (simplex[i][j] - best[j])).clamp(lower[j], upper[j]);
                    }
                    let (fv, _) = eval(&simplex[i]);
                    values[i] = fv;
                }
            }
        }
    }

    // Identify best vertex after loop terminates.
    let mut best_idx = 0;
    for i in 1..=n {
        if values[i] < values[best_idx] {
            best_idx = i;
        }
    }
    let best_sse = values[best_idx];
    let rmse = if n_res > 0 && best_sse.is_finite() {
        (best_sse / n_res as f64).sqrt()
    } else {
        f64::NAN
    };

    FitResult {
        params: simplex[best_idx].clone(),
        sse: best_sse,
        rmse,
        iterations,
        converged,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fits_two_parameter_quadratic_model() {
        // Synthetic data generated from y = a * x^2 + b * x with a = 1.75, b = -2.5.
        let true_a = 1.75;
        let true_b = -2.5;
        let xs = [0.5, 1.0, 2.0, 3.0, 4.0, 5.0];
        let measurements: Vec<Measurement> = xs
            .iter()
            .enumerate()
            .map(|(i, &x)| {
                let y = true_a * x * x + true_b * x;
                Measurement::new(format!("m{i}"), y, 1.0)
            })
            .collect();

        let result = fit_least_squares(
            &[0.5, 0.0],
            &[-10.0, -10.0],
            &[10.0, 10.0],
            |params| {
                let (a, b) = (params[0], params[1]);
                xs.iter()
                    .zip(measurements.iter())
                    .map(|(&x, m)| m.weight * (a * x * x + b * x - m.target))
                    .collect()
            },
            1e-8,
            1000,
        );

        assert!(result.converged, "fit should converge");
        assert!(
            (result.params[0] - true_a).abs() < 1e-4,
            "expected a ≈ {true_a}, got {}",
            result.params[0]
        );
        assert!(
            (result.params[1] - true_b).abs() < 1e-4,
            "expected b ≈ {true_b}, got {}",
            result.params[1]
        );
        assert!(
            result.rmse < 1e-4,
            "expected rmse < 1e-4, got {}",
            result.rmse
        );
    }
}
