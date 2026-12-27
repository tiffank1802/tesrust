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

/// Analytic partial derivatives of a single scalar equation row:
/// `(connection partials [(ConnId, Quantity, df/dx)], optional component partial (CompVar, df/dvar))`.
pub type AnalyticJacobianRow = (
    Vec<(ConnId, crate::units::Quantity, f64)>,
    Option<(CompVar, f64)>,
);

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

    /// Evaluate vector-valued residuals for `key` (used by [`crate::solver::Network::solve`]
    /// for multi-port / multi-fluid equations such as two-sided heat exchangers,
    /// drums, combustion stoichiometry, and reactors).
    ///
    /// Defaults to wrapping [`Component::eval_residual`] in a 1-element `Vec`.
    fn eval_residuals(
        &self,
        key: &EquationKey,
        conns: &[crate::connections::Connection],
        backend: &dyn crate::fluid::FluidBackend,
    ) -> Vec<f64> {
        self.eval_residual(key, conns, backend).into_iter().collect()
    }

    /// Optional analytic partial derivatives for a scalar equation `key`.
    ///
    /// Returning `Some((conn_partials, comp_partial))` lets the sparse Newton
    /// solver populate exact Jacobian entries without finite-difference
    /// residual perturbations. Defaults to `None` (finite-difference fallback).
    fn eval_jacobian_row(
        &self,
        _key: &EquationKey,
        _conns: &[crate::connections::Connection],
        _backend: &dyn crate::fluid::FluidBackend,
    ) -> Option<AnalyticJacobianRow> {
        None
    }

    /// Optional analytic partial derivatives for a (possibly vector-valued)
    /// equation `key`, returning one [`AnalyticJacobianRow`] per residual entry
    /// produced by [`Component::eval_residuals`].
    ///
    /// Defaults to wrapping [`Component::eval_jacobian_row`] in a 1-element `Vec`.
    fn eval_jacobian_rows(
        &self,
        key: &EquationKey,
        conns: &[crate::connections::Connection],
        backend: &dyn crate::fluid::FluidBackend,
    ) -> Option<Vec<AnalyticJacobianRow>> {
        self.eval_jacobian_row(key, conns, backend).map(|r| vec![r])
    }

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
    /// Two-sided heat-exchanger energy balance:
    /// `m_in1·(h_out1-h_in1) + m_in2·(h_out2-h_in2) = 0`.
    EnergyBalanceConstraints,
    /// Heat-transfer coefficient × area: `m_in1·(h_out1-h_in1) + UA·lmtd = 0`.
    UA,
    /// Offdesign UA from a characteristic: `Q + UA_design·f·lmtd = 0`.
    UAChar,
    /// Upper terminal temperature difference: `ttd_u - (T_in1 - T_out2)`.
    TtdU,
    /// Lower terminal temperature difference: `ttd_l - (T_out1 - T_in2)`.
    TtdL,
    /// Minimum terminal temperature difference: `ttd_min - min(ttd_l, ttd_u)`.
    TtdMin,
    /// Hot-side effectiveness: `eff_hot - Δh_hot/Δh_max`.
    EffHot,
    /// Cold-side effectiveness: `eff_cold - Δh_cold/Δh_max`.
    EffCold,
    /// Maximum effectiveness: `eff_max - Δh_max/Δh_max`.
    EffMax,
    /// NTU heat-exchanger: `Q + ε·C_min·(T_in1 - T_in2)`.
    NTU,
    /// Effectiveness (NTU method): `eps - f(NTU, C_r)`.
    Eps,
    /// Desuperheater: forces hot-side outlet to saturated vapour.
    SaturatedGas,
    /// Condenser subcooling.
    Subcooling,
    /// Darcy pressure-drop equation.
    Darcy,
    /// Hazen–Williams pressure-drop equation.
    HazenWilliams,
    /// Solar collector energy balance `Q - (E·A·eta_opt - Q_loss)`.
    SolarEnergy,
    /// Solar collector heat-loss equation.
    QLoss,
    /// Energy-converter efficiency: `E_in·eta - E_out`.
    EtaFunc,
    /// Energy-converter power difference: `E_in - E_out - delta_power`.
    DeltaPower,
    /// Power/heat connector balance: `±E + m·(h_out - h_in)`.
    EnergyConnectorBalance,
    /// Droplet/equilibrium separator saturated outlet.
    SaturatedOutlet,
    /// Equilibrium-separator outlet-state equation.
    OutletState,
    /// Pressure equality (structure matrix, e.g. cycle closer / nodes).
    PressureEquality,
    /// Node fluid balance: `Σ m_in·x_in - m_out·x_out` per fluid.
    FluidBalance,
    /// Combustion stoichiometry residual (vector, scalarized as max abs).
    Stoichiometry,
    /// Combustion air/fuel ratio: `lamb - n_oxygen/n_oxygen_stoich`.
    Lambda,
    /// Combustion thermal input: `ti - LHV·m_fuel`.
    Ti,
    /// Combustion-engine heat to the working fluid.
    Q1,
    /// Combustion-engine heat to the cooling water.
    Q2,
    /// Combustion-engine thermal-input vs. power characteristic.
    TiPChar,
    /// Combustion-engine Q1 characteristic.
    Q1Char,
    /// Combustion-engine Q2 characteristic.
    Q2Char,
    /// Combustion-engine Qloss characteristic.
    QlossChar,
    /// Reactor mass-flow relation (e.g. H2/O2 stoichiometric ratio).
    ReactorMassFlow,
    /// Reactor specific energy: `P - m·e`.
    SpecificEnergy,
    /// Reactor heat output: `Q - m·(h_out - h_in)`.
    Heat,
    /// Reactor gas-temperature equation.
    GasTemperature,
    /// Displacement energy balance with heat-dissipation ratio.
    EnergyBalanceGroup,
    /// Displacement isentropic-efficiency group.
    EtaSGroup,
    /// Displacement isentropic-efficiency polynomial group.
    EtaSPolyGroup,
    /// Displacement volumetric-efficiency group (rpm).
    EtaVolGroup,
    /// Displacement volumetric-efficiency group (frequency).
    EtaVolFrequencyGroup,
    /// Displacement volumetric-efficiency polynomial group (rpm).
    EtaVolPolyGroup,
    /// Displacement volumetric-efficiency polynomial group (frequency).
    EtaVolPolyFrequencyGroup,
    /// Steam-turbine Baumann wetness-rule isentropic efficiency.
    EtaSWet,
    /// Turbo-compressor 2-D efficiency map.
    CharMapEtaS,
    /// Turbo-compressor 2-D pressure-ratio map.
    CharMapPr,
    /// Subsystem pressure equality.
    PressureEqualityConstraint,
    /// Subsystem enthalpy equality.
    EnthalpyEqualityConstraint,
    /// Subsystem power-connector equality.
    PowerEqualityConstraint,
    /// Subsystem heat-connector equality.
    HeatEqualityConstraint,
    /// Ejector pressure / entrainment model residual.
    EjectorModel,
    /// Stodola's cone law for offdesign steam/gas turbines.
    ConeLaw,
    /// Hydraulic flow-resistance (`zeta`) pressure-loss equation.
    Zeta,
    /// Pipe thermal heat-loss equation (`Q + kA*(T_mean - T_amb) = 0`).
    ThermalLoss,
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
            EquationKey::EnergyBalanceConstraints => "energy_balance_constraints",
            EquationKey::UA => "UA",
            EquationKey::UAChar => "UA_char",
            EquationKey::TtdU => "ttd_u",
            EquationKey::TtdL => "ttd_l",
            EquationKey::TtdMin => "ttd_min",
            EquationKey::EffHot => "eff_hot",
            EquationKey::EffCold => "eff_cold",
            EquationKey::EffMax => "eff_max",
            EquationKey::NTU => "NTU",
            EquationKey::Eps => "eps",
            EquationKey::SaturatedGas => "saturated_gas",
            EquationKey::Subcooling => "subcooling",
            EquationKey::Darcy => "darcy",
            EquationKey::HazenWilliams => "hazen_williams",
            EquationKey::SolarEnergy => "solar_energy",
            EquationKey::QLoss => "Q_loss",
            EquationKey::EtaFunc => "eta",
            EquationKey::DeltaPower => "delta_power",
            EquationKey::EnergyConnectorBalance => "energy_connector_balance",
            EquationKey::SaturatedOutlet => "saturated_outlet",
            EquationKey::OutletState => "outlet_state",
            EquationKey::PressureEquality => "pressure_equality",
            EquationKey::FluidBalance => "fluid_balance",
            EquationKey::Stoichiometry => "stoichiometry",
            EquationKey::Lambda => "lambda",
            EquationKey::Ti => "ti",
            EquationKey::Q1 => "Q1",
            EquationKey::Q2 => "Q2",
            EquationKey::TiPChar => "tiP_char",
            EquationKey::Q1Char => "Q1_char",
            EquationKey::Q2Char => "Q2_char",
            EquationKey::QlossChar => "Qloss_char",
            EquationKey::ReactorMassFlow => "reactor_mass_flow",
            EquationKey::SpecificEnergy => "specific_energy",
            EquationKey::Heat => "heat",
            EquationKey::GasTemperature => "gas_temperature",
            EquationKey::EnergyBalanceGroup => "energy_balance_group",
            EquationKey::EtaSGroup => "eta_s_group",
            EquationKey::EtaSPolyGroup => "eta_s_poly_group",
            EquationKey::EtaVolGroup => "eta_vol_group",
            EquationKey::EtaVolFrequencyGroup => "eta_vol_frequency_group",
            EquationKey::EtaVolPolyGroup => "eta_vol_poly_group",
            EquationKey::EtaVolPolyFrequencyGroup => "eta_vol_poly_frequency_group",
            EquationKey::EtaSWet => "eta_s_wet",
            EquationKey::CharMapEtaS => "char_map_eta_s",
            EquationKey::CharMapPr => "char_map_pr",
            EquationKey::PressureEqualityConstraint => "pressure_equality_constraint",
            EquationKey::EnthalpyEqualityConstraint => "enthalpy_equality_constraint",
            EquationKey::PowerEqualityConstraint => "power_equality_constraint",
            EquationKey::HeatEqualityConstraint => "heat_equality_constraint",
            EquationKey::EjectorModel => "ejector_model",
            EquationKey::ConeLaw => "cone",
            EquationKey::Zeta => "zeta",
            EquationKey::ThermalLoss => "thermal_loss",
        }
    }
}
