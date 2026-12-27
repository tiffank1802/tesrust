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
#[derive(Debug, Clone)]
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
}

/// The result of one problem evaluation.
#[derive(Debug, Clone)]
pub struct EvaluationResult {
    /// The (sense-adjusted, penalized) objective values.
    pub fitness: Vec<f64>,
    /// The constraint residuals.
    pub constraints: Vec<f64>,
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
}
