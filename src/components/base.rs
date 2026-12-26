//! The component base struct and the [`Component`] trait.
//!
//! [`ComponentBase`] carries the bookkeeping shared by every component: the
//! handle, the label, the port lists (inlets, outlets, power/heat connectors)
//! and the parameter map. The [`Component`] trait supplies the equation
//! evaluation the solver needs.

use crate::connections::ConnId;
use crate::data::property::ComponentProperties;

/// A stable handle to a component stored in the network's component `Vec`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct CompId(pub usize);

/// The common bookkeeping embedded in every component.
#[derive(Debug, Clone)]
pub struct ComponentBase {
    /// Handle into the network's component list.
    pub id: CompId,
    /// User-facing label.
    pub label: String,
    /// Fluid-inlet connection ids (`in1`, `in2`, …).
    pub inl: Vec<ConnId>,
    /// Fluid-outlet connection ids (`out1`, `out2`, …).
    pub outl: Vec<ConnId>,
    /// Power-connector connection ids.
    pub power_inl: Vec<ConnId>,
    /// Power-connector (outlet) connection ids.
    pub power_outl: Vec<ConnId>,
    /// Heat-connector connection ids.
    pub heat_inl: Vec<ConnId>,
    /// Heat-connector (outlet) connection ids.
    pub heat_outl: Vec<ConnId>,
    /// Component-level power `P` (SI, W) if set.
    pub power: Option<f64>,
    /// Component-level heat transfer `Q` (SI, W) if set.
    pub heat: Option<f64>,
    /// Component parameters (name → container).
    pub params: ComponentProperties,
}

impl ComponentBase {
    /// Create a new base component.
    pub fn new(id: CompId, label: &str) -> Self {
        ComponentBase {
            id,
            label: label.to_string(),
            inl: Vec::new(),
            outl: Vec::new(),
            power_inl: Vec::new(),
            power_outl: Vec::new(),
            heat_inl: Vec::new(),
            heat_outl: Vec::new(),
            power: None,
            heat: None,
            params: ComponentProperties::new(),
        }
    }

    /// First inlet connection, if any.
    pub fn inlet(&self) -> Option<ConnId> {
        self.inl.first().copied()
    }

    /// First outlet connection, if any.
    pub fn outlet(&self) -> Option<ConnId> {
        self.outl.first().copied()
    }

    /// First power-inlet connection, if any.
    pub fn power_inlet(&self) -> Option<ConnId> {
        self.power_inl.first().copied()
    }
}

/// The kind of a component-level solver variable (e.g. a component's power
/// `P` or heat transfer `Q`), as opposed to a connection-level variable.
///
/// TESPy lets component parameters be solver variables (`is_var=True`); the
/// Rust solver treats them uniformly with connection variables.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum CompVar {
    /// Power `P`, W.
    Power,
    /// Heat transfer `Q`, W.
    Heat,
}

/// The equation interface the solver uses.
///
/// A component provides a list of equations (via [`Component::equations`]);
/// each equation is identified by a key and evaluated by
/// [`Component::eval_residual`]. The solver uses [`Component::dependents`] to
/// build the Jacobian sparsity pattern. This mirrors TESPy's
/// `get_mandatory_constraints()` + `func`/`dependents` pair, but uses a
/// lightweight key instead of a `Box<dyn Fn>` (DIRECTIVES.md §2).
pub trait Component {
    /// The embedded base bookkeeping.
    fn base(&self) -> &ComponentBase;

    /// Mutable access to the base.
    fn base_mut(&mut self) -> &mut ComponentBase;

    /// The name of this component type (e.g. `"Pump"`).
    fn kind(&self) -> &str;

    /// Downcast to `Any` so callers can access concrete component fields
    /// (e.g. setting `eta_s` on a `Pump` stored as a trait object).
    fn as_any(&self) -> &dyn std::any::Any;

    /// Mutable downcast to `Any`.
    fn as_any_mut(&mut self) -> &mut dyn std::any::Any;

    /// The ordered list of equation keys this component contributes.
    fn equation_keys(&self) -> Vec<EquationKey>;

    /// Evaluate the residual of the equation identified by `key`.
    ///
    /// Returns `None` if the equation is not applicable (e.g. a characteristic
    /// equation that is not set). `conns` is the full network connection list
    /// (indexed by [`ConnId`]); `backend` provides fluid properties.
    fn eval_residual(
        &self,
        key: &EquationKey,
        conns: &[crate::connections::Connection],
        backend: &dyn crate::fluid::FluidBackend,
    ) -> Option<f64>;

    /// The connection-state dependents of the equation identified by `key`,
    /// as a flat list of `(ConnId, Quantity)` pairs. Used to build the
    /// Jacobian sparsity pattern.
    fn dependents(&self, key: &EquationKey) -> Vec<(ConnId, crate::units::Quantity)>;

    /// Component-level solver variables this component supports (e.g. power
    /// `P`, heat `Q`). Whether each is a solver variable or a given value is
    /// decided by the network: a value already set is treated as given, an
    /// unset one becomes a solver variable. Mirrors TESPy's `P.is_var`.
    /// Defaults to empty.
    fn comp_vars(&self) -> Vec<CompVar> {
        Vec::new()
    }

    /// Current value of a component-level variable (SI units). Used as the
    /// starting value / working value during the solve.
    fn comp_var_value(&self, var: CompVar) -> f64 {
        match var {
            CompVar::Power => self.base().power.unwrap_or(f64::NAN),
            CompVar::Heat => self.base().heat.unwrap_or(f64::NAN),
        }
    }

    /// Set a component-level variable (SI units). Called by the solver to
    /// store a solved value.
    fn set_comp_var(&mut self, var: CompVar, value: f64) {
        let b = self.base_mut();
        match var {
            CompVar::Power => b.power = Some(value),
            CompVar::Heat => b.heat = Some(value),
        }
    }
}

/// A lightweight, hashable equation identifier.
///
/// Replaces TESPy's `Box<dyn Fn>` closure keys with a plain enum, so equations
/// can be matched and stored without dynamic dispatch or self-references
/// (DIRECTIVES.md §2).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum EquationKey {
    /// Mass-flow equality between inlet and outlet (structural).
    MassFlowEquality,
    /// Fluid-composition equality between inlet and outlet (structural).
    FluidEquality,
    /// Energy-balance equation (structural).
    EnergyBalance,
    /// Isentropic-efficiency equation.
    IsentropicEfficiency,
    /// Pressure-ratio equation.
    PressureRatio,
    /// Pressure-difference equation.
    PressureDifference,
    /// Isentropic-efficiency characteristic.
    EtaSChar,
    /// Flow characteristic.
    FlowChar,
    /// Hydraulic-head equation.
    HydraulicHead,
}

impl EquationKey {
    /// A stable string name for diagnostics and fixtures.
    pub fn as_str(&self) -> &'static str {
        match self {
            EquationKey::MassFlowEquality => "mass_flow_equality",
            EquationKey::FluidEquality => "fluid_equality",
            EquationKey::EnergyBalance => "energy_balance",
            EquationKey::IsentropicEfficiency => "eta_s",
            EquationKey::PressureRatio => "pr",
            EquationKey::PressureDifference => "dp",
            EquationKey::EtaSChar => "eta_s_char",
            EquationKey::FlowChar => "flow_char",
            EquationKey::HydraulicHead => "head",
        }
    }
}
