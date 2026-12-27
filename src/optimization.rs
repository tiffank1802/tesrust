//! Optimization problem formulation.
//!
//! Mirrors `tespy.tools.optimization.OptimizationProblem`. An
//! [`OptimizationProblem`] wraps a model (anything that can set parameters
//! from flat decision variables, read objectives and KPIs, and report
//! constraints) together with flat dictionaries of decision variables,
//! constraints and objectives.
//!
//! The model abstraction is the [`OptimizationModel`] trait: it receives the
//! decision variables as a flat `HashMap` and reports back the objective
//! values, the constraint violations and the KPI values. This mirrors
//! TESPy's `ModelTemplate` interface without depending on an external solver.

use std::collections::HashMap;

/// A model that can be wrapped in an [`OptimizationProblem`].
///
/// Implementations receive the flat decision variables in
/// [`OptimizationModel::solve`], and report back the objective values, the
/// constraint residuals and the KPI values.
pub trait OptimizationModel {
    /// Solve (or evaluate) the model with the given decision variables.
    fn solve(&mut self, variables: &HashMap<String, f64>);
    /// The objective values, in the same order as the problem's objectives.
    fn objectives(&self, objectives: &[String]) -> Vec<f64>;
    /// The KPI values, in the same order as the problem's KPI list.
    fn kpis(&self, kpis: &[String]) -> Vec<f64>;
    /// The current value of a named parameter (for constraint bounds that
    /// reference another parameter).
    fn parameter(&self, name: &str) -> f64;
    /// Penalize the objectives by the constraint residuals (used when
    /// `penalty_instead_of_constraints` is set).
    fn penalize(&self, objectives: Vec<f64>, constraints: Vec<f64>) -> Vec<f64> {
        let penalty: f64 = constraints.iter().map(|c| c.abs()).sum();
        objectives.into_iter().map(|f| f + penalty).collect()
    }
}

/// Bounds for a decision variable.
#[derive(Debug, Clone)]
pub struct Bounds {
    /// Lower bound (optional).
    pub min: Option<f64>,
    /// Upper bound (optional).
    pub max: Option<f64>,
}

impl Bounds {
    /// Create bounds from a lower and upper value.
    pub fn new(min: f64, max: f64) -> Self {
        Bounds { min: Some(min), max: Some(max) }
    }
    /// Create unbounded bounds.
    pub fn unbounded() -> Self {
        Bounds { min: None, max: None }
    }
}

/// A constraint on a parameter: a numeric bound or a cross-parameter
/// reference (the bound is another parameter's name).
#[derive(Debug, Clone)]
pub struct Constraint {
    /// Lower bound (numeric or parameter name).
    pub min: Option<ConstraintBound>,
    /// Upper bound (numeric or parameter name).
    pub max: Option<ConstraintBound>,
}

/// A constraint bound: either a numeric value or a reference to another
/// parameter's value.
#[derive(Debug, Clone)]
pub enum ConstraintBound {
    /// A numeric value.
    Numeric(f64),
    /// A reference to another parameter's value.
    Parameter(String),
}

impl ConstraintBound {
    /// Resolve the bound against the model's parameters (if a reference).
    fn resolve(&self, model: &dyn OptimizationModel) -> f64 {
        match self {
            ConstraintBound::Numeric(v) => *v,
            ConstraintBound::Parameter(name) => model.parameter(name),
        }
    }
}

/// An optimization problem wrapping a model.
pub struct OptimizationProblem {
    model: Box<dyn OptimizationModel>,
    /// Flat decision variables and their bounds.
    pub variables: HashMap<String, Bounds>,
    /// Flat parameter constraints.
    pub constraints: HashMap<String, Constraint>,
    /// Objective parameter names.
    pub objective: Vec<String>,
    /// Whether each objective is minimized (true) or maximized (false).
    pub minimize: Vec<bool>,
    /// KPI parameter names to log at each evaluation.
    pub kpi: Vec<String>,
    /// Whether constraints are penalized instead of enforced.
    pub penalty_instead_of_constraints: bool,
    /// The order of decision variables.
    variable_list: Vec<String>,
    /// The constraint descriptions, in evaluation order.
    constraint_list: Vec<String>,
    /// Evaluation log.
    pub log: Vec<HashMap<String, f64>>,
}

impl OptimizationProblem {
    /// Create a new optimization problem wrapping `model`.
    pub fn new(model: Box<dyn OptimizationModel>) -> Self {
        OptimizationProblem {
            model,
            variables: HashMap::new(),
            constraints: HashMap::new(),
            objective: Vec::new(),
            minimize: Vec::new(),
            kpi: Vec::new(),
            penalty_instead_of_constraints: false,
            variable_list: Vec::new(),
            constraint_list: Vec::new(),
            log: Vec::new(),
        }
    }

    /// Add a decision variable with bounds.
    pub fn add_variable(&mut self, name: &str, bounds: Bounds) {
        self.variables.insert(name.to_string(), bounds);
        self.variable_list.push(name.to_string());
    }

    /// Add a parameter constraint and record its description.
    pub fn add_constraint(&mut self, name: &str, constraint: Constraint) {
        let mut desc = name.to_string();
        if let Some(min) = &constraint.min {
            match min {
                ConstraintBound::Numeric(v) => desc.push_str(&format!(">={v}")),
                ConstraintBound::Parameter(p) => desc.push_str(&format!(">={p}")),
            }
        }
        if let Some(max) = &constraint.max {
            match max {
                ConstraintBound::Numeric(v) => desc.push_str(&format!("<={v}")),
                ConstraintBound::Parameter(p) => desc.push_str(&format!("<={p}")),
            }
        }
        self.constraints.insert(name.to_string(), constraint);
        self.constraint_list.push(desc);
    }

    /// Set the objectives and their sense.
    pub fn set_objective(&mut self, objective: Vec<String>, minimize: Vec<bool>) {
        if objective.len() != minimize.len() {
            return;
        }
        self.objective = objective;
        self.minimize = minimize;
    }

    /// Set the KPI parameters.
    pub fn set_kpi(&mut self, kpi: Vec<String>) {
        self.kpi = kpi;
    }

    /// Enable penalizing constraints instead of enforcing them directly.
    pub fn set_penalty_instead_of_constraints(&mut self, penalty: bool) {
        self.penalty_instead_of_constraints = penalty;
    }

    /// Evaluate the problem at a point given as a flat vector of decision
    /// variables (in the order the variables were added).
    pub fn evaluate(&mut self, x: &[f64]) -> EvaluationResult {
        // Map the flat vector to a name→value dictionary.
        let mut vars: HashMap<String, f64> = HashMap::new();
        for (name, val) in self.variable_list.iter().zip(x.iter()) {
            vars.insert(name.clone(), *val);
        }
        self.model.solve(&vars);

        let fitness = self.model.objectives(&self.objective);
        // Apply the minimize/maximize sense: minimize ⇒ value, maximize ⇒ -value.
        let mut _fitness: Vec<f64> = fitness
            .iter()
            .zip(self.minimize.iter())
            .map(|(f, min)| if *min { *f } else { -f })
            .collect();
        for f in _fitness.iter_mut() {
            if f.is_nan() {
                *f = 1e21;
            }
        }

        let c = self.evaluate_constraints();

        if self.penalty_instead_of_constraints {
            _fitness = self.model.penalize(_fitness, c.clone());
        }

        let kpi = self.model.kpis(&self.kpi);

        let mut log_entry = HashMap::new();
        for (name, val) in self.variable_list.iter().zip(x.iter()) {
            log_entry.insert(name.clone(), *val);
        }
        for (name, val) in self.objective.iter().zip(fitness.iter()) {
            log_entry.insert(name.clone(), *val);
        }
        for (name, val) in self.constraint_list.iter().zip(c.iter()) {
            log_entry.insert(name.clone(), *val);
        }
        for (name, val) in self.kpi.iter().zip(kpi.iter()) {
            log_entry.insert(name.clone(), *val);
        }
        self.log.push(log_entry);

        EvaluationResult { fitness: _fitness, constraints: c }
    }

    /// Evaluate the constraint residuals (limit - actual / actual - limit).
    fn evaluate_constraints(&self) -> Vec<f64> {
        let mut evaluation = Vec::new();
        for (param_name, constraint) in &self.constraints {
            let actual = self.model.parameter(param_name);
            if let Some(min) = &constraint.min {
                let limit = min.resolve(self.model.as_ref());
                evaluation.push(limit - actual);
            }
            if let Some(max) = &constraint.max {
                let limit = max.resolve(self.model.as_ref());
                evaluation.push(actual - limit);
            }
        }
        evaluation
    }

    /// The number of decision variables.
    pub fn n_var(&self) -> usize {
        self.variable_list.len()
    }

    /// The number of objectives.
    pub fn n_obj(&self) -> usize {
        self.objective.len()
    }

    /// The number of constraints.
    pub fn n_constraints(&self) -> usize {
        self.constraint_list.len()
    }

    /// Solve the bounded, possibly constrained single-objective optimization
    /// problem using a deterministic hybrid Differential Evolution (DE) +
    /// multi-start Nelder–Mead simplex polishing optimizer.
    ///
    /// - Respects variable bounds in [`Self::variables`] (handling finite,
    ///   half-bounded, and unbounded dimensions).
    /// - Handles both minimization and maximization via [`Self::minimize`]
    ///   (through [`Self::evaluate`], which returns sense-adjusted `fitness`).
    /// - Enforces parameter constraints (`c_i <= 0` feasible) via Deb's
    ///   feasibility rules during DE global exploration and an adaptive exact
    ///   L1 + quadratic barrier penalty during multi-start Nelder–Mead
    ///   polishing.
    /// - Never exceeds `max_evals` model evaluations and is completely
    ///   deterministic.
    pub fn optimize_bounded(&mut self, max_evals: usize) -> OptimizationResult {
        const FEAS_TOL: f64 = 1e-7;

        let dim = self.n_var();
        if max_evals == 0 {
            return OptimizationResult {
                best_x: Vec::new(),
                best_fitness: f64::INFINITY,
                best_constraints: Vec::new(),
                feasible: false,
                evaluations: 0,
            };
        }

        if dim == 0 {
            let res = self.evaluate(&[]);
            let fit = res.fitness.first().copied().unwrap_or(0.0);
            let viol = constraint_violation(&res.constraints);
            return OptimizationResult {
                best_x: Vec::new(),
                best_fitness: fit,
                best_constraints: res.constraints,
                feasible: viol <= FEAS_TOL,
                evaluations: 1,
            };
        }

        // Collect hard clamping bounds and finite sampling box per decision variable.
        let hard_bounds: Vec<(Option<f64>, Option<f64>)> = self
            .variable_list
            .iter()
            .map(|name| {
                let b = self.variables.get(name);
                let lo = b.and_then(|v| v.min);
                let hi = b.and_then(|v| v.max);
                match (lo, hi) {
                    (Some(a), Some(b)) if a > b => (Some(b), Some(a)),
                    other => other,
                }
            })
            .collect();

        let sample_box: Vec<(f64, f64)> = hard_bounds
            .iter()
            .map(|&(lo, hi)| match (lo, hi) {
                (Some(a), Some(b)) => (a, b),
                (Some(a), None) => (a, a + a.abs().max(1.0) * 10.0),
                (None, Some(b)) => (b - b.abs().max(1.0) * 10.0, b),
                (None, None) => (-10.0, 10.0),
            })
            .collect();

        let mut ctx = EvalContext {
            prob: self,
            hard_bounds,
            evals: 0,
            max_evals,
            feas_tol: FEAS_TOL,
            best: None,
        };

        // Stage 1: Differential Evolution (global search with Deb's feasibility rules).
        let de_budget = if max_evals <= 20 {
            max_evals
        } else {
            ((max_evals as f64) * 0.65).round() as usize
        };
        let pop_size = (8 * dim).clamp(16, 40).min((de_budget / 3).max(4)).min(de_budget);

        let mut rng = DeterministicRng::new(0x9E37_79B9_7F4A_7C15);
        let mut pop: Vec<Candidate> = Vec::with_capacity(pop_size);

        // Initialize population with box center + low-discrepancy Halton sequence.
        for i in 0..pop_size {
            let mut x = vec![0.0; dim];
            if i == 0 {
                for d in 0..dim {
                    x[d] = 0.5 * (sample_box[d].0 + sample_box[d].1);
                }
            } else {
                for d in 0..dim {
                    let u = halton_value(i, d);
                    x[d] = sample_box[d].0 + u * (sample_box[d].1 - sample_box[d].0);
                }
            }
            if let Some(c) = ctx.eval_with_limit(&x, de_budget) {
                pop.push(c);
            } else {
                break;
            }
        }

        // Run DE generations (alternating DE/current-to-best/1/bin and DE/rand/1/bin).
        let mut gen = 0usize;
        while ctx.evals < de_budget && pop.len() >= 4 {
            let mut best_idx = 0usize;
            for idx in 1..pop.len() {
                if is_better_deb(&pop[idx], &pop[best_idx], FEAS_TOL) {
                    best_idx = idx;
                }
            }
            let best_x_gen = pop[best_idx].x.clone();

            for i in 0..pop.len() {
                if ctx.evals >= de_budget {
                    break;
                }
                let (r1, r2, r3) = pick_three_distinct(&mut rng, pop.len(), i);
                // Mild deterministic jitter on F and CR for robust convergence.
                let f_scale = 0.5 + 0.35 * rng.next_f64();
                let cr = if (gen + i) % 2 == 0 { 0.9 } else { 0.7 };
                let j_rand = rng.next_usize(dim);

                let mut trial = pop[i].x.clone();
                let use_best = (gen + i) % 2 == 0;
                for j in 0..dim {
                    if j == j_rand || rng.next_f64() < cr {
                        trial[j] = if use_best {
                            pop[i].x[j]
                                + f_scale * (best_x_gen[j] - pop[i].x[j])
                                + f_scale * (pop[r1].x[j] - pop[r2].x[j])
                        } else {
                            pop[r1].x[j] + f_scale * (pop[r2].x[j] - pop[r3].x[j])
                        };
                    }
                }
                ctx.clamp_vec(&mut trial);

                if let Some(cand) = ctx.eval_with_limit(&trial, de_budget) {
                    if is_better_deb(&cand, &pop[i], FEAS_TOL) {
                        pop[i] = cand;
                    }
                } else {
                    break;
                }
            }
            gen += 1;
        }

        // Stage 2: Multi-start Nelder–Mead polishing from top distinct DE elites.
        if ctx.evals < max_evals && !pop.is_empty() {
            // Sort population by Deb's feasibility rule.
            pop.sort_by(|a, b| cmp_deb(a, b, FEAS_TOL));

            // Pick up to 2 distinct starting points (global best + a spatially separated elite).
            let mut starts: Vec<Candidate> = Vec::new();
            if let Some(ref b) = ctx.best {
                starts.push(b.clone());
            } else {
                starts.push(pop[0].clone());
            }
            let box_diag: f64 = sample_box
                .iter()
                .map(|&(a, b)| (b - a).powi(2))
                .sum::<f64>()
                .sqrt()
                .max(1e-6);
            for cand in &pop {
                if starts.len() >= 2 {
                    break;
                }
                let dist: f64 = cand
                    .x
                    .iter()
                    .zip(starts[0].x.iter())
                    .map(|(a, b)| (a - b).powi(2))
                    .sum::<f64>()
                    .sqrt();
                if dist > 0.05 * box_diag {
                    starts.push(cand.clone());
                }
            }

            let remaining_total = max_evals - ctx.evals;
            let n_starts = starts.len();
            for (s_idx, start_cand) in starts.into_iter().enumerate() {
                if ctx.evals >= max_evals {
                    break;
                }
                let share = if s_idx + 1 == n_starts {
                    max_evals - ctx.evals
                } else {
                    (remaining_total * 2 / 3).min(max_evals - ctx.evals)
                };
                if share < dim + 2 {
                    continue;
                }

                // Exact L1 + quadratic barrier merit; run 2 passes (axis-aligned then rotated/refined)
                // so active diagonal constraints (e.g. x + y >= c) cannot trap the simplex.
                let pass1_budget = (share * 6 / 10).max(dim + 2).min(share);
                let mut cur_x = start_cand.x.clone();
                let base_scale = start_cand.fitness.abs().max(1.0);
                let mut rho1 = 1e4 * base_scale;
                let mut rho2 = 1e5 * base_scale;

                for pass in 0..2 {
                    let pass_limit = if pass == 0 {
                        (ctx.evals + pass1_budget).min(max_evals)
                    } else {
                        (ctx.evals + share.saturating_sub(pass1_budget)).min(max_evals)
                    };
                    if ctx.evals >= pass_limit {
                        break;
                    }
                    let step_frac = if pass == 0 { 0.08 } else { 0.015 };
                    let rotated = pass == 1;
                    let polished = nelder_mead_polish(
                        &cur_x,
                        &sample_box,
                        step_frac,
                        rotated,
                        rho1,
                        rho2,
                        pass_limit.saturating_sub(ctx.evals),
                        &mut |x| ctx.eval_with_limit(x, pass_limit),
                    );
                    if let Some(p) = polished {
                        cur_x = p.x;
                        if p.violation > FEAS_TOL {
                            rho1 *= 50.0;
                            rho2 *= 50.0;
                        }
                    }
                }
            }
        }

        let evals = ctx.evals;
        match ctx.best {
            Some(b) => OptimizationResult {
                best_x: b.x,
                best_fitness: b.fitness,
                best_constraints: b.constraints,
                feasible: b.violation <= FEAS_TOL,
                evaluations: evals,
            },
            None => OptimizationResult {
                best_x: Vec::new(),
                best_fitness: f64::INFINITY,
                best_constraints: Vec::new(),
                feasible: false,
                evaluations: evals,
            },
        }
    }
}

struct EvalContext<'a> {
    prob: &'a mut OptimizationProblem,
    hard_bounds: Vec<(Option<f64>, Option<f64>)>,
    evals: usize,
    max_evals: usize,
    feas_tol: f64,
    best: Option<Candidate>,
}

impl EvalContext<'_> {
    fn clamp_vec(&self, x: &mut [f64]) {
        for (v, &(lo, hi)) in x.iter_mut().zip(self.hard_bounds.iter()) {
            if !v.is_finite() {
                *v = 0.0;
            }
            if let Some(a) = lo {
                if *v < a {
                    *v = a;
                }
            }
            if let Some(b) = hi {
                if *v > b {
                    *v = b;
                }
            }
        }
    }

    fn eval_with_limit(&mut self, raw_x: &[f64], limit: usize) -> Option<Candidate> {
        let cap = limit.min(self.max_evals);
        if self.evals >= cap {
            return None;
        }
        let mut x = raw_x.to_vec();
        self.clamp_vec(&mut x);
        let res = self.prob.evaluate(&x);
        self.evals += 1;
        let raw_fit = res.fitness.first().copied().unwrap_or(0.0);
        let fitness = if raw_fit.is_finite() { raw_fit } else { 1e21 };
        let violation = constraint_violation(&res.constraints);
        let cand = Candidate {
            x,
            fitness,
            constraints: res.constraints,
            violation,
        };
        let replace = match &self.best {
            None => true,
            Some(b) => is_better_deb(&cand, b, self.feas_tol),
        };
        if replace {
            self.best = Some(cand.clone());
        }
        Some(cand)
    }
}

/// The result of one problem evaluation.
#[derive(Debug, Clone)]
pub struct EvaluationResult {
    /// The (sense-adjusted, penalized) objective values.
    pub fitness: Vec<f64>,
    /// The constraint residuals.
    pub constraints: Vec<f64>,
}

/// The result of running [`OptimizationProblem::optimize_bounded`].
#[derive(Debug, Clone)]
pub struct OptimizationResult {
    /// Best decision vector found (in variable insertion order).
    pub best_x: Vec<f64>,
    /// Best sense-adjusted objective value (`fitness[0]` from
    /// [`OptimizationProblem::evaluate`], i.e. `f` when minimizing and `-f`
    /// when maximizing).
    pub best_fitness: f64,
    /// Constraint residuals at `best_x` (`<= 0` indicates satisfaction).
    pub best_constraints: Vec<f64>,
    /// Whether `best_x` satisfies all parameter constraints within tolerance.
    pub feasible: bool,
    /// Total number of model evaluations performed.
    pub evaluations: usize,
}

#[derive(Debug, Clone)]
struct Candidate {
    x: Vec<f64>,
    fitness: f64,
    constraints: Vec<f64>,
    violation: f64,
}

/// Total L1 constraint violation `sum(max(0, c_i))`; non-finite residuals yield `1e21`.
fn constraint_violation(constraints: &[f64]) -> f64 {
    let mut v = 0.0;
    for &c in constraints {
        if !c.is_finite() {
            return 1e21;
        }
        if c > 0.0 {
            v += c;
        }
    }
    v
}

/// Deb's feasibility-first comparison: feasible points always beat infeasible
/// ones; among feasible points, smaller `fitness` wins; among infeasible
/// points, smaller `violation` wins.
fn is_better_deb(a: &Candidate, b: &Candidate, feas_tol: f64) -> bool {
    let a_feas = a.violation <= feas_tol;
    let b_feas = b.violation <= feas_tol;
    match (a_feas, b_feas) {
        (true, false) => true,
        (false, true) => false,
        (true, true) => {
            if (a.fitness - b.fitness).abs() > 1e-12 {
                a.fitness < b.fitness
            } else {
                a.violation < b.violation
            }
        }
        (false, false) => {
            if (a.violation - b.violation).abs() > 1e-12 {
                a.violation < b.violation
            } else {
                a.fitness < b.fitness
            }
        }
    }
}

fn cmp_deb(a: &Candidate, b: &Candidate, feas_tol: f64) -> std::cmp::Ordering {
    if is_better_deb(a, b, feas_tol) {
        std::cmp::Ordering::Less
    } else if is_better_deb(b, a, feas_tol) {
        std::cmp::Ordering::Greater
    } else {
        std::cmp::Ordering::Equal
    }
}

/// Exact L1 + quadratic penalty merit value used by Nelder–Mead polishing.
fn penalized_merit(cand: &Candidate, rho1: f64, rho2: f64) -> f64 {
    if !cand.fitness.is_finite() || !cand.violation.is_finite() {
        return 1e30;
    }
    if cand.violation == 0.0 {
        return cand.fitness;
    }
    let l2: f64 = cand
        .constraints
        .iter()
        .map(|&c| {
            if !c.is_finite() {
                1e12
            } else if c > 0.0 {
                c * c
            } else {
                0.0
            }
        })
        .sum();
    cand.fitness + rho1 * cand.violation + rho2 * l2
}

/// Deterministic Xorshift64* PRNG (zero external crate dependencies).
struct DeterministicRng {
    state: u64,
}

impl DeterministicRng {
    fn new(seed: u64) -> Self {
        Self {
            state: if seed == 0 { 0x9E37_79B9_7F4A_7C15 } else { seed },
        }
    }

    fn next_u64(&mut self) -> u64 {
        let mut x = self.state;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        self.state = x;
        x.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }

    fn next_f64(&mut self) -> f64 {
        // Uniform in [0, 1) using top 53 bits.
        ((self.next_u64() >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
    }

    fn next_usize(&mut self, bound: usize) -> usize {
        (self.next_u64() as usize) % bound
    }
}

/// First 25 primes for low-discrepancy Halton sequence initialization.
const HALTON_PRIMES: [usize; 25] = [
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97,
];

fn halton_value(mut index: usize, dim: usize) -> f64 {
    let base = HALTON_PRIMES[dim % HALTON_PRIMES.len()];
    let mut f = 1.0;
    let mut r = 0.0;
    while index > 0 {
        f /= base as f64;
        r += f * (index % base) as f64;
        index /= base;
    }
    r
}

fn pick_three_distinct(rng: &mut DeterministicRng, n: usize, exclude: usize) -> (usize, usize, usize) {
    let mut r1 = rng.next_usize(n);
    while r1 == exclude {
        r1 = rng.next_usize(n);
    }
    let mut r2 = rng.next_usize(n);
    while r2 == exclude || r2 == r1 {
        r2 = rng.next_usize(n);
    }
    let mut r3 = rng.next_usize(n);
    while r3 == exclude || r3 == r1 || r3 == r2 {
        r3 = rng.next_usize(n);
    }
    (r1, r2, r3)
}

/// Bounded Nelder–Mead simplex polishing over a penalized merit function.
#[allow(clippy::too_many_arguments)]
fn nelder_mead_polish<F>(
    x0: &[f64],
    sample_box: &[(f64, f64)],
    step_frac: f64,
    rotated: bool,
    rho1: f64,
    rho2: f64,
    max_steps_hint: usize,
    eval: &mut F,
) -> Option<Candidate>
where
    F: FnMut(&[f64]) -> Option<Candidate>,
{
    let dim = x0.len();
    let mut simplex: Vec<(Candidate, f64)> = Vec::with_capacity(dim + 1);

    let c0 = eval(x0)?;
    let m0 = penalized_merit(&c0, rho1, rho2);
    simplex.push((c0, m0));

    // Build initial simplex vertices (axis-aligned or diagonally rotated).
    for k in 0..dim {
        let mut v = x0.to_vec();
        if !rotated || dim == 1 {
            let span = (sample_box[k].1 - sample_box[k].0).abs().max(1e-3);
            let mut step = step_frac * span;
            if v[k] + step > sample_box[k].1 {
                step = -step;
            }
            v[k] += step;
        } else {
            // Orthogonal-style diagonal basis to break alignment with linear constraints.
            for j in 0..dim {
                let span = (sample_box[j].1 - sample_box[j].0).abs().max(1e-3);
                let sign = if j == k {
                    1.0
                } else if (j + k) % 2 == 0 {
                    0.5
                } else {
                    -0.5
                };
                v[j] += sign * step_frac * span / (dim as f64).sqrt();
            }
        }
        let Some(ck) = eval(&v) else {
            break;
        };
        let mk = penalized_merit(&ck, rho1, rho2);
        simplex.push((ck, mk));
    }

    if simplex.len() < dim + 1 {
        simplex.sort_by(|a, b| a.1.total_cmp(&b.1));
        return simplex.into_iter().next().map(|(c, _)| c);
    }

    let mut centroid = vec![0.0; dim];
    let mut trial = vec![0.0; dim];

    for _ in 0..max_steps_hint.max(1) {
        simplex.sort_by(|a, b| a.1.total_cmp(&b.1));

        // Convergence check on both simplex diameter and merit spread.
        let mut max_diam = 0.0f64;
        for v in simplex.iter().skip(1) {
            let d = v
                .0
                .x
                .iter()
                .zip(simplex[0].0.x.iter())
                .map(|(a, b)| (a - b).abs())
                .fold(0.0f64, f64::max);
            max_diam = max_diam.max(d);
        }
        if max_diam < 1e-9 && (simplex[dim].1 - simplex[0].1).abs() < 1e-11 {
            break;
        }

        // Centroid of best `dim` vertices.
        for c in centroid.iter_mut() {
            *c = 0.0;
        }
        for (cand, _) in simplex.iter().take(dim) {
            for j in 0..dim {
                centroid[j] += cand.x[j];
            }
        }
        for c in centroid.iter_mut() {
            *c /= dim as f64;
        }

        // Reflection: x_r = centroid + alpha * (centroid - x_worst), alpha = 1.0
        for j in 0..dim {
            trial[j] = 2.0 * centroid[j] - simplex[dim].0.x[j];
        }
        let Some(c_r) = eval(&trial) else { break };
        let m_r = penalized_merit(&c_r, rho1, rho2);

        if m_r < simplex[0].1 {
            // Expansion: x_e = centroid + 2 * (x_r - centroid)
            for j in 0..dim {
                trial[j] = centroid[j] + 2.0 * (c_r.x[j] - centroid[j]);
            }
            if let Some(c_e) = eval(&trial) {
                let m_e = penalized_merit(&c_e, rho1, rho2);
                if m_e < m_r {
                    simplex[dim] = (c_e, m_e);
                } else {
                    simplex[dim] = (c_r, m_r);
                }
            } else {
                simplex[dim] = (c_r, m_r);
                break;
            }
        } else if m_r < simplex[dim - 1].1 {
            simplex[dim] = (c_r, m_r);
        } else {
            // Contraction (outside if m_r < m_worst, else inside).
            if m_r < simplex[dim].1 {
                for j in 0..dim {
                    trial[j] = centroid[j] + 0.5 * (c_r.x[j] - centroid[j]);
                }
            } else {
                for j in 0..dim {
                    trial[j] = centroid[j] + 0.5 * (simplex[dim].0.x[j] - centroid[j]);
                }
            }
            let Some(c_c) = eval(&trial) else { break };
            let m_c = penalized_merit(&c_c, rho1, rho2);
            if m_c < m_r.min(simplex[dim].1) {
                simplex[dim] = (c_c, m_c);
            } else {
                // Shrink toward best vertex.
                let best_x = simplex[0].0.x.clone();
                let mut exhausted = false;
                for slot in simplex.iter_mut().skip(1) {
                    for j in 0..dim {
                        trial[j] = best_x[j] + 0.5 * (slot.0.x[j] - best_x[j]);
                    }
                    if let Some(c_s) = eval(&trial) {
                        let m_s = penalized_merit(&c_s, rho1, rho2);
                        *slot = (c_s, m_s);
                    } else {
                        exhausted = true;
                        break;
                    }
                }
                if exhausted {
                    break;
                }
            }
        }
    }

    simplex.sort_by(|a, b| a.1.total_cmp(&b.1));
    simplex.into_iter().next().map(|(c, _)| c)
}

#[cfg(test)]
mod tests {
    use super::*;

    struct QuadraticModel {
        x: f64,
        y: f64,
    }

    impl OptimizationModel for QuadraticModel {
        fn solve(&mut self, variables: &HashMap<String, f64>) {
            self.x = variables.get("x").copied().unwrap_or(0.0);
            self.y = variables.get("y").copied().unwrap_or(0.0);
        }
        fn objectives(&self, objectives: &[String]) -> Vec<f64> {
            objectives.iter().map(|o| match o.as_str() {
                "f" => self.x * self.x + self.y * self.y,
                _ => 0.0,
            }).collect()
        }
        fn kpis(&self, kpis: &[String]) -> Vec<f64> {
            kpis.iter().map(|k| match k.as_str() {
                "x" => self.x,
                "y" => self.y,
                _ => 0.0,
            }).collect()
        }
        fn parameter(&self, name: &str) -> f64 {
            match name {
                "x" => self.x,
                "y" => self.y,
                "sum" => self.x + self.y,
                _ => f64::NAN,
            }
        }
    }

    struct RosenbrockModel {
        x: f64,
        y: f64,
    }

    impl OptimizationModel for RosenbrockModel {
        fn solve(&mut self, variables: &HashMap<String, f64>) {
            self.x = variables.get("x").copied().unwrap_or(0.0);
            self.y = variables.get("y").copied().unwrap_or(0.0);
        }
        fn objectives(&self, objectives: &[String]) -> Vec<f64> {
            objectives
                .iter()
                .map(|o| match o.as_str() {
                    "rosen" => {
                        let a = 1.0 - self.x;
                        let b = self.y - self.x * self.x;
                        a * a + 100.0 * b * b
                    }
                    "profit" => {
                        // Concave maximization target: max at (1.5, -0.5) with value 10.0
                        10.0 - (self.x - 1.5).powi(2) - (self.y + 0.5).powi(2)
                    }
                    _ => 0.0,
                })
                .collect()
        }
        fn kpis(&self, _kpis: &[String]) -> Vec<f64> {
            Vec::new()
        }
        fn parameter(&self, name: &str) -> f64 {
            match name {
                "x" => self.x,
                "y" => self.y,
                "sum" => self.x + self.y,
                _ => f64::NAN,
            }
        }
    }

    #[test]
    fn evaluate_returns_fitness_and_constraints() {
        let mut prob = OptimizationProblem::new(Box::new(QuadraticModel { x: 0.0, y: 0.0 }));
        prob.add_variable("x", Bounds::new(-10.0, 10.0));
        prob.add_variable("y", Bounds::new(-10.0, 10.0));
        prob.add_constraint("x", Constraint { min: Some(ConstraintBound::Numeric(-5.0)), max: Some(ConstraintBound::Numeric(5.0)) });
        prob.set_objective(vec!["f".into()], vec![true]);
        prob.set_kpi(vec!["x".into(), "y".into()]);
        assert_eq!(prob.n_var(), 2);
        assert_eq!(prob.n_obj(), 1);

        let res = prob.evaluate(&[1.0, 2.0]);
        assert_eq!(res.fitness, vec![5.0]);
        assert_eq!(res.constraints.len(), 2);
        // x=1: min limit - actual = -5 - 1 = -6; actual - max = 1 - 5 = -4
        assert_eq!(res.constraints[0], -6.0);
        assert_eq!(res.constraints[1], -4.0);
        assert_eq!(prob.log.len(), 1);
    }

    #[test]
    fn optimize_bounded_finds_constrained_quadratic_minimum() {
        // min x^2 + y^2  s.t. x + y >= 1.5, x, y in [-5, 5]
        // Active boundary global minimum: x = 0.75, y = 0.75, f = 1.125
        let mut prob = OptimizationProblem::new(Box::new(QuadraticModel { x: 0.0, y: 0.0 }));
        prob.add_variable("x", Bounds::new(-5.0, 5.0));
        prob.add_variable("y", Bounds::new(-5.0, 5.0));
        prob.add_constraint(
            "sum",
            Constraint {
                min: Some(ConstraintBound::Numeric(1.5)),
                max: None,
            },
        );
        prob.set_objective(vec!["f".into()], vec![true]);

        let res = prob.optimize_bounded(1_200);
        assert!(res.feasible, "expected feasible result: {res:?}");
        assert!(res.evaluations <= 1_200);
        assert!(
            (res.best_x[0] - 0.75).abs() < 1e-3,
            "x = {}, expected 0.75",
            res.best_x[0]
        );
        assert!(
            (res.best_x[1] - 0.75).abs() < 1e-3,
            "y = {}, expected 0.75",
            res.best_x[1]
        );
        assert!(
            (res.best_fitness - 1.125).abs() < 1e-3,
            "f = {}, expected 1.125",
            res.best_fitness
        );
    }

    #[test]
    fn optimize_bounded_finds_constrained_rosenbrock_minimum() {
        // min (1 - x)^2 + 100*(y - x^2)^2  s.t. x + y >= 1.5, x, y in [-2, 3]
        // Global minimum is (1.0, 1.0) with f = 0.0 (strictly inside feasible region x + y = 2.0 >= 1.5)
        let mut prob = OptimizationProblem::new(Box::new(RosenbrockModel { x: 0.0, y: 0.0 }));
        prob.add_variable("x", Bounds::new(-2.0, 3.0));
        prob.add_variable("y", Bounds::new(-2.0, 3.0));
        prob.add_constraint(
            "sum",
            Constraint {
                min: Some(ConstraintBound::Numeric(1.5)),
                max: None,
            },
        );
        prob.set_objective(vec!["rosen".into()], vec![true]);

        let res = prob.optimize_bounded(2_500);
        assert!(res.feasible, "expected feasible result: {res:?}");
        assert!(res.evaluations <= 2_500);
        assert!(
            (res.best_x[0] - 1.0).abs() < 1e-3,
            "x = {}, expected 1.0",
            res.best_x[0]
        );
        assert!(
            (res.best_x[1] - 1.0).abs() < 1e-3,
            "y = {}, expected 1.0",
            res.best_x[1]
        );
        assert!(res.best_fitness < 1e-4, "f = {}", res.best_fitness);
    }

    #[test]
    fn optimize_bounded_handles_constrained_maximization_and_determinism() {
        // max 10 - (x - 1.5)^2 - (y + 0.5)^2  s.t. x + y <= 0.5, x, y in [-3, 3]
        // Unconstrained max (1.5, -0.5) has x + y = 1.0 > 0.5 (infeasible).
        // Constrained max on x + y = 0.5 is (1.25, -0.75) with profit = 10 - 0.0625 - 0.0625 = 9.875
        // Sense-adjusted best_fitness = -9.875.
        let run = || {
            let mut prob = OptimizationProblem::new(Box::new(RosenbrockModel { x: 0.0, y: 0.0 }));
            prob.add_variable("x", Bounds::new(-3.0, 3.0));
            prob.add_variable("y", Bounds::new(-3.0, 3.0));
            prob.add_constraint(
                "sum",
                Constraint {
                    min: None,
                    max: Some(ConstraintBound::Numeric(0.5)),
                },
            );
            prob.set_objective(vec!["profit".into()], vec![false]);
            prob.optimize_bounded(1_200)
        };

        let res1 = run();
        let res2 = run();
        assert_eq!(res1.best_x, res2.best_x, "optimizer must be deterministic");
        assert_eq!(res1.best_fitness, res2.best_fitness);
        assert!(res1.feasible, "expected feasible result: {res1:?}");
        assert!(
            (res1.best_x[0] - 1.25).abs() < 1e-3,
            "x = {}, expected 1.25",
            res1.best_x[0]
        );
        assert!(
            (res1.best_x[1] + 0.75).abs() < 1e-3,
            "y = {}, expected -0.75",
            res1.best_x[1]
        );
        assert!(
            (res1.best_fitness + 9.875).abs() < 1e-3,
            "best_fitness = {}, expected -9.875",
            res1.best_fitness
        );
    }

    #[test]
    fn optimize_bounded_finds_active_boundary_rosenbrock_minimum() {
        // min (1 - x)^2 + 100*(y - x^2)^2  s.t. x + y >= 2.5, x, y in [-2, 3]
        // Unconstrained min (1, 1) is infeasible; exact constrained optimum on x + y = 2.5 is
        // (1.15816859, 1.34183141) with f = 0.02504005.
        let mut prob = OptimizationProblem::new(Box::new(RosenbrockModel { x: 0.0, y: 0.0 }));
        prob.add_variable("x", Bounds::new(-2.0, 3.0));
        prob.add_variable("y", Bounds::new(-2.0, 3.0));
        prob.add_constraint(
            "sum",
            Constraint {
                min: Some(ConstraintBound::Numeric(2.5)),
                max: None,
            },
        );
        prob.set_objective(vec!["rosen".into()], vec![true]);

        let res = prob.optimize_bounded(2_500);
        assert!(res.feasible, "expected feasible result: {res:?}");
        assert!(res.evaluations <= 2_500);
        assert!(
            (res.best_x[0] - 1.158_168_6).abs() < 1e-3,
            "x = {}, expected 1.1581686",
            res.best_x[0]
        );
        assert!(
            (res.best_x[1] - 1.341_831_4).abs() < 1e-3,
            "y = {}, expected 1.3418314",
            res.best_x[1]
        );
        assert!(
            (res.best_fitness - 0.025_040_05).abs() < 1e-3,
            "f = {}, expected 0.02504005",
            res.best_fitness
        );
    }
}
