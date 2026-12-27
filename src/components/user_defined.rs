//! User-defined equations and variables (PARITY.md §13).
//!
//! Mirrors `tespy.tools.helpers.UserDefinedEquation` and
//! `tespy.tools.helpers.UserDefinedVariable`. A [`UserDefinedEquation`]
//! implements [`Component`] so it can be added directly to a network and
//! evaluated uniformly alongside built-in components.

use std::fmt;
use std::sync::Arc;

use super::base::{CompId, Component, ComponentBase, EquationKey};
use crate::connections::{ConnId, Connection};
use crate::fluid::FluidBackend;
use crate::units::Quantity;

/// Closure type for evaluating a [`UserDefinedEquation`] residual.
pub type ResidualFn = Arc<dyn Fn(&[Connection], &dyn FluidBackend) -> f64 + Send + Sync>;

/// Closure type for evaluating a [`UserDefinedEquation`] that also accesses
/// standalone [`UserDefinedVariable`] values from the network.
pub type ResidualWithVarsFn =
    Arc<dyn Fn(&[Connection], &dyn FluidBackend, &[f64]) -> f64 + Send + Sync>;

/// A standalone scalar variable not tied to a connection or component parameter.
///
/// Mirrors `tespy.tools.helpers.UserDefinedVariable`.
#[derive(Debug, Clone, PartialEq)]
pub struct UserDefinedVariable {
    /// User-facing label.
    pub label: String,
    /// Current value (SI units).
    pub val: f64,
    /// Lower bound (SI units).
    pub min_val: f64,
    /// Upper bound (SI units).
    pub max_val: f64,
}

impl UserDefinedVariable {
    /// Create a new user-defined scalar variable.
    pub fn new(label: impl Into<String>, val: f64, min_val: f64, max_val: f64) -> Self {
        Self {
            label: label.into(),
            val,
            min_val,
            max_val,
        }
    }
}

/// A user-defined scalar equation implementing [`Component`].
///
/// Mirrors `tespy.tools.helpers.UserDefinedEquation`. Because [`EquationKey`]
/// is a closed enum without a custom variant, the equation is registered under
/// [`EquationKey::EnergyBalance`].
#[derive(Clone)]
pub struct UserDefinedEquation {
    /// Embedded component bookkeeping.
    pub base: ComponentBase,
    /// Name of this user-defined equation.
    pub name: String,
    /// Connections referenced by this equation.
    pub conns: Vec<ConnId>,
    /// Dependent `(connection, quantity)` pairs for Jacobian sparsity.
    pub deps: Vec<(ConnId, Quantity)>,
    /// Indices into `Network::user_variables` referenced by this equation.
    pub user_var_indices: Vec<usize>,
    /// Residual evaluation closure (connections + backend).
    func: ResidualFn,
    /// Optional residual closure that also receives `Network::user_variables`.
    func_with_vars: Option<ResidualWithVarsFn>,
}

impl fmt::Debug for UserDefinedEquation {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("UserDefinedEquation")
            .field("base", &self.base)
            .field("name", &self.name)
            .field("conns", &self.conns)
            .field("deps", &self.deps)
            .field("func", &"<closure>")
            .finish()
    }
}

impl UserDefinedEquation {
    /// Create a new user-defined equation component.
    pub fn new(
        id: CompId,
        label: &str,
        name: impl Into<String>,
        conns: Vec<ConnId>,
        deps: Vec<(ConnId, Quantity)>,
        func: impl Fn(&[Connection], &dyn FluidBackend) -> f64 + Send + Sync + 'static,
    ) -> Self {
        Self {
            base: ComponentBase::new(id, label),
            name: name.into(),
            conns,
            deps,
            user_var_indices: Vec::new(),
            func: Arc::new(func),
            func_with_vars: None,
        }
    }

    /// Create a user-defined equation that also depends on standalone
    /// [`UserDefinedVariable`]s registered via `Network::add_user_variable`.
    pub fn with_user_vars(
        id: CompId,
        label: &str,
        name: impl Into<String>,
        conns: Vec<ConnId>,
        deps: Vec<(ConnId, Quantity)>,
        user_var_indices: Vec<usize>,
        func: impl Fn(&[Connection], &dyn FluidBackend, &[f64]) -> f64 + Send + Sync + 'static,
    ) -> Self {
        Self {
            base: ComponentBase::new(id, label),
            name: name.into(),
            conns,
            deps,
            user_var_indices,
            func: Arc::new(|_, _| 0.0),
            func_with_vars: Some(Arc::new(func)),
        }
    }

    /// Evaluate the residual given connections, backend, and current values of
    /// `Network::user_variables`.
    pub fn eval_with_user_vars(
        &self,
        conns: &[Connection],
        backend: &dyn FluidBackend,
        user_vars: &[f64],
    ) -> f64 {
        if let Some(ref f) = self.func_with_vars {
            f(conns, backend, user_vars)
        } else {
            (self.func)(conns, backend)
        }
    }

    /// Whether this equation depends on any standalone `UserDefinedVariable`.
    pub fn uses_user_vars(&self) -> bool {
        self.func_with_vars.is_some()
    }
}

impl Component for UserDefinedEquation {
    fn base(&self) -> &ComponentBase {
        &self.base
    }

    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base
    }

    fn kind(&self) -> &str {
        "UserDefinedEquation"
    }

    fn as_any(&self) -> &dyn std::any::Any {
        self
    }

    fn as_any_mut(&mut self) -> &mut dyn std::any::Any {
        self
    }

    fn equation_keys(&self) -> Vec<EquationKey> {
        vec![EquationKey::EnergyBalance]
    }

    fn eval_residual(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        backend: &dyn FluidBackend,
    ) -> Option<f64> {
        match key {
            EquationKey::EnergyBalance => Some((self.func)(conns, backend)),
            _ => None,
        }
    }

    fn dependents(&self, key: &EquationKey) -> Vec<(ConnId, Quantity)> {
        match key {
            EquationKey::EnergyBalance => self.deps.clone(),
            _ => Vec::new(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::connections::ConnectionBase;
    use crate::fluid::MockFluidBackend;

    #[test]
    fn user_defined_variable_new() {
        let var = UserDefinedVariable::new("x", 1.5, 0.0, 10.0);
        assert_eq!(var.label, "x");
        assert_eq!(var.val, 1.5);
        assert_eq!(var.min_val, 0.0);
        assert_eq!(var.max_val, 10.0);
    }

    #[test]
    fn user_defined_equation_residual_and_dependents() {
        let mut c0 = Connection::new(ConnectionBase::new(
            ConnId(0),
            "c0",
            (CompId(1), "out1".into()),
            (CompId(2), "in1".into()),
        ));
        c0.base_mut().m = 2.0;
        c0.base_mut().p = 1.5e5;

        let mut c1 = Connection::new(ConnectionBase::new(
            ConnId(1),
            "c1",
            (CompId(2), "out1".into()),
            (CompId(3), "in1".into()),
        ));
        c1.base_mut().m = 1.25;
        c1.base_mut().p = 1.0e5;

        let deps = vec![
            (ConnId(0), Quantity::MassFlow),
            (ConnId(1), Quantity::MassFlow),
        ];
        let ude = UserDefinedEquation::new(
            CompId(0),
            "ude_mass_diff",
            "mass_diff",
            vec![ConnId(0), ConnId(1)],
            deps.clone(),
            |conns, _backend| conns[0].base().m - conns[1].base().m,
        );

        let backend = MockFluidBackend::new();
        let conns = vec![c0, c1];

        assert_eq!(ude.kind(), "UserDefinedEquation");
        assert_eq!(ude.equation_keys(), vec![EquationKey::EnergyBalance]);
        assert_eq!(
            ude.eval_residual(&EquationKey::EnergyBalance, &conns, &backend),
            Some(0.75)
        );
        assert_eq!(
            ude.eval_residual(&EquationKey::PressureRatio, &conns, &backend),
            None
        );
        assert_eq!(ude.dependents(&EquationKey::EnergyBalance), deps);
        assert!(ude.dependents(&EquationKey::PressureRatio).is_empty());

        let cloned = ude.clone();
        assert_eq!(cloned.name, "mass_diff");
        assert!(format!("{cloned:?}").contains("UserDefinedEquation"));
    }
}
