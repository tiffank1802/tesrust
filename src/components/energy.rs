//! Energy components: power/heat buses, energy sources/sinks, and the
//! Generator/Motor energy converters.
//!
//! Mirrors `tespy.components.energy` and `tespy.components.power`.
//!
//! These components operate on energy flows `E` (W) carried by
//! [`crate::connections::power_connection::PowerConnection`] /
//! [`crate::connections::power_connection::HeatConnection`]. The energy values
//! are stored on the component as parameters so the equation residuals are
//! evaluable independently of the (Phase-3) power-connection solver
//! propagation; the `power_inl`/`power_outl`/`heat_inl`/`heat_outl` port lists
//! record the topology.

use super::base::{Component, ComponentBase, CompId, CompVar, EquationKey};
use crate::data::SimpleDataContainer;
use crate::units::Quantity;

/// Shared energy-bus behaviour: an energy balance over inlet/outlet flows.
#[derive(Debug, Clone)]
pub struct EnergyBus {
    pub base: ComponentBase,
    /// Energy flows at the inlet connections, W.
    pub e_inl: Vec<f64>,
    /// Energy flows at the outlet connections, W.
    pub e_outl: Vec<f64>,
}

impl EnergyBus {
    /// Create an energy bus.
    pub fn new(id: CompId, label: &str) -> Self {
        EnergyBus { base: ComponentBase::new(id, label), e_inl: Vec::new(), e_outl: Vec::new() }
    }
    /// Add an inlet energy flow.
    pub fn add_e_inl(&mut self, e: f64) {
        self.e_inl.push(e);
    }
    /// Add an outlet energy flow.
    pub fn add_e_outl(&mut self, e: f64) {
        self.e_outl.push(e);
    }
    /// Set the `i`-th inlet energy flow.
    pub fn set_e_inl(&mut self, i: usize, e: f64) {
        if i < self.e_inl.len() {
            self.e_inl[i] = e;
        } else {
            self.e_inl.push(e);
        }
    }
    /// Set the `i`-th outlet energy flow.
    pub fn set_e_outl(&mut self, i: usize, e: f64) {
        if i < self.e_outl.len() {
            self.e_outl[i] = e;
        } else {
            self.e_outl.push(e);
        }
    }
    /// The total inlet energy flow, W.
    pub fn e_in_total(&self) -> f64 {
        self.e_inl.iter().sum()
    }
    /// The total outlet energy flow, W.
    pub fn e_out_total(&self) -> f64 {
        self.e_outl.iter().sum()
    }
}

impl Component for EnergyBus {
    fn base(&self) -> &ComponentBase {
        &self.base
    }
    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base
    }
    fn kind(&self) -> &str {
        "EnergyBus"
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
        _conns: &[crate::connections::Connection],
        _backend: &dyn crate::fluid::FluidBackend,
    ) -> Option<f64> {
        match key {
            EquationKey::EnergyBalance => Some(self.e_in_total() - self.e_out_total()),
            _ => None,
        }
    }
    fn dependents(&self, key: &EquationKey) -> Vec<(crate::connections::ConnId, Quantity)> {
        let mut v = Vec::new();
        let _ = key;
        for id in self.base.power_inl.iter().chain(self.base.heat_inl.iter()) {
            v.push((*id, Quantity::Power));
        }
        for id in self.base.power_outl.iter().chain(self.base.heat_outl.iter()) {
            v.push((*id, Quantity::Power));
        }
        v
    }
}

/// A bus that balances power flows.
#[derive(Debug, Clone)]
pub struct PowerBus {
    pub base: EnergyBus,
}

impl PowerBus {
    /// Create a power bus.
    pub fn new(id: CompId, label: &str) -> Self {
        PowerBus { base: EnergyBus::new(id, label) }
    }
}

impl Component for PowerBus {
    fn base(&self) -> &ComponentBase {
        &self.base.base
    }
    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base.base
    }
    fn kind(&self) -> &str {
        "PowerBus"
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
    fn as_any_mut(&mut self) -> &mut dyn std::any::Any {
        self
    }
    fn equation_keys(&self) -> Vec<EquationKey> {
        self.base.equation_keys()
    }
    fn eval_residual(
        &self,
        key: &EquationKey,
        conns: &[crate::connections::Connection],
        backend: &dyn crate::fluid::FluidBackend,
    ) -> Option<f64> {
        self.base.eval_residual(key, conns, backend)
    }
    fn dependents(&self, key: &EquationKey) -> Vec<(crate::connections::ConnId, Quantity)> {
        self.base.dependents(key)
    }
}

/// A bus that balances heat flows.
#[derive(Debug, Clone)]
pub struct HeatBus {
    pub base: EnergyBus,
}

impl HeatBus {
    /// Create a heat bus.
    pub fn new(id: CompId, label: &str) -> Self {
        HeatBus { base: EnergyBus::new(id, label) }
    }
}

impl Component for HeatBus {
    fn base(&self) -> &ComponentBase {
        &self.base.base
    }
    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base.base
    }
    fn kind(&self) -> &str {
        "HeatBus"
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
    fn as_any_mut(&mut self) -> &mut dyn std::any::Any {
        self
    }
    fn equation_keys(&self) -> Vec<EquationKey> {
        self.base.equation_keys()
    }
    fn eval_residual(
        &self,
        key: &EquationKey,
        conns: &[crate::connections::Connection],
        backend: &dyn crate::fluid::FluidBackend,
    ) -> Option<f64> {
        self.base.eval_residual(key, conns, backend)
    }
    fn dependents(&self, key: &EquationKey) -> Vec<(crate::connections::ConnId, Quantity)> {
        self.base.dependents(key)
    }
}

/// A boundary component that absorbs a single power flow.
#[derive(Debug, Clone)]
pub struct PowerSink {
    pub base: ComponentBase,
    /// The absorbed power flow, W.
    pub e: f64,
}

impl PowerSink {
    /// Create a power sink.
    pub fn new(id: CompId, label: &str) -> Self {
        let mut base = ComponentBase::new(id, label);
        base.params.set("E", SimpleDataContainer::with_value(f64::NAN, f64::NAN, None));
        PowerSink { base, e: f64::NAN }
    }
    /// Set the absorbed power flow (W).
    pub fn set_e(&mut self, e: f64) {
        self.e = e;
        self.base.power = Some(e);
        self.base.params.set("E", SimpleDataContainer::with_value(e, e, None));
    }
}

impl Component for PowerSink {
    fn base(&self) -> &ComponentBase {
        &self.base
    }
    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base
    }
    fn kind(&self) -> &str {
        "PowerSink"
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
    fn as_any_mut(&mut self) -> &mut dyn std::any::Any {
        self
    }
    fn equation_keys(&self) -> Vec<EquationKey> {
        Vec::new()
    }
    fn eval_residual(
        &self,
        _key: &EquationKey,
        _conns: &[crate::connections::Connection],
        _backend: &dyn crate::fluid::FluidBackend,
    ) -> Option<f64> {
        None
    }
    fn dependents(&self, _key: &EquationKey) -> Vec<(crate::connections::ConnId, Quantity)> {
        Vec::new()
    }
    fn comp_vars(&self) -> Vec<CompVar> {
        vec![CompVar::Power]
    }
}

/// A boundary component that emits a single power flow.
#[derive(Debug, Clone)]
pub struct PowerSource {
    pub base: ComponentBase,
    /// The emitted power flow, W.
    pub e: f64,
}

impl PowerSource {
    /// Create a power source.
    pub fn new(id: CompId, label: &str) -> Self {
        let mut base = ComponentBase::new(id, label);
        base.params.set("E", SimpleDataContainer::with_value(f64::NAN, f64::NAN, None));
        PowerSource { base, e: f64::NAN }
    }
    /// Set the emitted power flow (W).
    pub fn set_e(&mut self, e: f64) {
        self.e = e;
        self.base.power = Some(e);
        self.base.params.set("E", SimpleDataContainer::with_value(e, e, None));
    }
}

impl Component for PowerSource {
    fn base(&self) -> &ComponentBase {
        &self.base
    }
    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base
    }
    fn kind(&self) -> &str {
        "PowerSource"
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
    fn as_any_mut(&mut self) -> &mut dyn std::any::Any {
        self
    }
    fn equation_keys(&self) -> Vec<EquationKey> {
        Vec::new()
    }
    fn eval_residual(
        &self,
        _key: &EquationKey,
        _conns: &[crate::connections::Connection],
        _backend: &dyn crate::fluid::FluidBackend,
    ) -> Option<f64> {
        None
    }
    fn dependents(&self, _key: &EquationKey) -> Vec<(crate::connections::ConnId, Quantity)> {
        Vec::new()
    }
    fn comp_vars(&self) -> Vec<CompVar> {
        vec![CompVar::Power]
    }
}

/// A boundary component that absorbs a single heat flow.
#[derive(Debug, Clone)]
pub struct HeatSink {
    pub base: ComponentBase,
    /// The absorbed heat flow, W.
    pub q: f64,
}

impl HeatSink {
    /// Create a heat sink.
    pub fn new(id: CompId, label: &str) -> Self {
        let mut base = ComponentBase::new(id, label);
        base.params.set("Q", SimpleDataContainer::with_value(f64::NAN, f64::NAN, None));
        HeatSink { base, q: f64::NAN }
    }
    /// Set the absorbed heat flow (W).
    pub fn set_q(&mut self, q: f64) {
        self.q = q;
        self.base.heat = Some(q);
        self.base.params.set("Q", SimpleDataContainer::with_value(q, q, None));
    }
}

impl Component for HeatSink {
    fn base(&self) -> &ComponentBase {
        &self.base
    }
    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base
    }
    fn kind(&self) -> &str {
        "HeatSink"
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
    fn as_any_mut(&mut self) -> &mut dyn std::any::Any {
        self
    }
    fn equation_keys(&self) -> Vec<EquationKey> {
        Vec::new()
    }
    fn eval_residual(
        &self,
        _key: &EquationKey,
        _conns: &[crate::connections::Connection],
        _backend: &dyn crate::fluid::FluidBackend,
    ) -> Option<f64> {
        None
    }
    fn dependents(&self, _key: &EquationKey) -> Vec<(crate::connections::ConnId, Quantity)> {
        Vec::new()
    }
    fn comp_vars(&self) -> Vec<CompVar> {
        vec![CompVar::Heat]
    }
}

/// A boundary component that emits a single heat flow.
#[derive(Debug, Clone)]
pub struct HeatSource {
    pub base: ComponentBase,
    /// The emitted heat flow, W.
    pub q: f64,
}

impl HeatSource {
    /// Create a heat source.
    pub fn new(id: CompId, label: &str) -> Self {
        let mut base = ComponentBase::new(id, label);
        base.params.set("Q", SimpleDataContainer::with_value(f64::NAN, f64::NAN, None));
        HeatSource { base, q: f64::NAN }
    }
    /// Set the emitted heat flow (W).
    pub fn set_q(&mut self, q: f64) {
        self.q = q;
        self.base.heat = Some(q);
        self.base.params.set("Q", SimpleDataContainer::with_value(q, q, None));
    }
}

impl Component for HeatSource {
    fn base(&self) -> &ComponentBase {
        &self.base
    }
    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base
    }
    fn kind(&self) -> &str {
        "HeatSource"
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
    fn as_any_mut(&mut self) -> &mut dyn std::any::Any {
        self
    }
    fn equation_keys(&self) -> Vec<EquationKey> {
        Vec::new()
    }
    fn eval_residual(
        &self,
        _key: &EquationKey,
        _conns: &[crate::connections::Connection],
        _backend: &dyn crate::fluid::FluidBackend,
    ) -> Option<f64> {
        None
    }
    fn dependents(&self, _key: &EquationKey) -> Vec<(crate::connections::ConnId, Quantity)> {
        Vec::new()
    }
    fn comp_vars(&self) -> Vec<CompVar> {
        vec![CompVar::Heat]
    }
}

/// Shared energy-converter behaviour (parent of Generator and Motor).
#[derive(Debug, Clone)]
pub struct EnergyConverter {
    pub base: ComponentBase,
    /// Energy flow at the power inlet, W.
    pub e_in: f64,
    /// Energy flow at the power outlet, W.
    pub e_out: f64,
    /// Efficiency.
    pub eta: f64,
    /// Power difference `E_in - E_out`, W.
    pub delta_power: f64,
}

impl EnergyConverter {
    /// Create an energy converter.
    pub fn new(id: CompId, label: &str) -> Self {
        let mut base = ComponentBase::new(id, label);
        for name in ["E_in", "E_out", "eta", "delta_power"] {
            base.params.set(name, SimpleDataContainer::with_value(f64::NAN, f64::NAN, None));
        }
        EnergyConverter { base, e_in: f64::NAN, e_out: f64::NAN, eta: f64::NAN, delta_power: f64::NAN }
    }
    /// Set the inlet energy flow (W).
    pub fn set_e_in(&mut self, e: f64) {
        self.e_in = e;
        self.base.params.set("E_in", SimpleDataContainer::with_value(e, e, None));
    }
    /// Set the outlet energy flow (W).
    pub fn set_e_out(&mut self, e: f64) {
        self.e_out = e;
        self.base.params.set("E_out", SimpleDataContainer::with_value(e, e, None));
    }
    /// Set the efficiency.
    pub fn set_eta(&mut self, eta: f64) {
        self.eta = eta;
        self.base.params.set("eta", SimpleDataContainer::with_value(eta, eta, None));
    }
    /// Set the power difference (W).
    pub fn set_delta_power(&mut self, dp: f64) {
        self.delta_power = dp;
        self.base.params.set("delta_power", SimpleDataContainer::with_value(dp, dp, None));
    }
}

impl Component for EnergyConverter {
    fn base(&self) -> &ComponentBase {
        &self.base
    }
    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base
    }
    fn kind(&self) -> &str {
        "EnergyConverter"
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
    fn as_any_mut(&mut self) -> &mut dyn std::any::Any {
        self
    }
    fn equation_keys(&self) -> Vec<EquationKey> {
        let mut keys = Vec::new();
        if !self.eta.is_nan() {
            keys.push(EquationKey::EtaFunc);
        }
        if !self.delta_power.is_nan() {
            keys.push(EquationKey::DeltaPower);
        }
        keys
    }
    fn eval_residual(
        &self,
        key: &EquationKey,
        _conns: &[crate::connections::Connection],
        _backend: &dyn crate::fluid::FluidBackend,
    ) -> Option<f64> {
        match key {
            EquationKey::EtaFunc => Some(self.e_in * self.eta - self.e_out),
            EquationKey::DeltaPower => Some(self.e_in - self.e_out - self.delta_power),
            _ => None,
        }
    }
    fn dependents(&self, key: &EquationKey) -> Vec<(crate::connections::ConnId, Quantity)> {
        let mut v = Vec::new();
        if let Some(id) = self.base.power_inl.first() {
            v.push((*id, Quantity::Power));
        }
        if let Some(id) = self.base.power_outl.first() {
            v.push((*id, Quantity::Power));
        }
        let _ = key;
        v
    }
    fn comp_vars(&self) -> Vec<CompVar> {
        vec![CompVar::Power]
    }
}

/// A generator: converts mechanical power into electrical power.
#[derive(Debug, Clone)]
pub struct Generator {
    pub base: EnergyConverter,
}

impl Generator {
    /// Create a generator.
    pub fn new(id: CompId, label: &str) -> Self {
        Generator { base: EnergyConverter::new(id, label) }
    }
    /// Set the inlet energy flow (W).
    pub fn set_e_in(&mut self, e: f64) {
        self.base.set_e_in(e);
    }
    /// Set the outlet energy flow (W).
    pub fn set_e_out(&mut self, e: f64) {
        self.base.set_e_out(e);
    }
    /// Set the efficiency.
    pub fn set_eta(&mut self, eta: f64) {
        self.base.set_eta(eta);
    }
    /// Set the power difference (W).
    pub fn set_delta_power(&mut self, dp: f64) {
        self.base.set_delta_power(dp);
    }
}

impl Component for Generator {
    fn base(&self) -> &ComponentBase {
        &self.base.base
    }
    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base.base
    }
    fn kind(&self) -> &str {
        "Generator"
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
    fn as_any_mut(&mut self) -> &mut dyn std::any::Any {
        self
    }
    fn equation_keys(&self) -> Vec<EquationKey> {
        self.base.equation_keys()
    }
    fn eval_residual(
        &self,
        key: &EquationKey,
        conns: &[crate::connections::Connection],
        backend: &dyn crate::fluid::FluidBackend,
    ) -> Option<f64> {
        self.base.eval_residual(key, conns, backend)
    }
    fn dependents(&self, key: &EquationKey) -> Vec<(crate::connections::ConnId, Quantity)> {
        self.base.dependents(key)
    }
    fn comp_vars(&self) -> Vec<CompVar> {
        self.base.comp_vars()
    }
}

/// A motor: converts electrical power into mechanical power.
#[derive(Debug, Clone)]
pub struct Motor {
    pub base: EnergyConverter,
}

impl Motor {
    /// Create a motor.
    pub fn new(id: CompId, label: &str) -> Self {
        Motor { base: EnergyConverter::new(id, label) }
    }
    /// Set the inlet energy flow (W).
    pub fn set_e_in(&mut self, e: f64) {
        self.base.set_e_in(e);
    }
    /// Set the outlet energy flow (W).
    pub fn set_e_out(&mut self, e: f64) {
        self.base.set_e_out(e);
    }
    /// Set the efficiency.
    pub fn set_eta(&mut self, eta: f64) {
        self.base.set_eta(eta);
    }
    /// Set the power difference (W).
    pub fn set_delta_power(&mut self, dp: f64) {
        self.base.set_delta_power(dp);
    }
}

impl Component for Motor {
    fn base(&self) -> &ComponentBase {
        &self.base.base
    }
    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base.base
    }
    fn kind(&self) -> &str {
        "Motor"
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
    fn as_any_mut(&mut self) -> &mut dyn std::any::Any {
        self
    }
    fn equation_keys(&self) -> Vec<EquationKey> {
        self.base.equation_keys()
    }
    fn eval_residual(
        &self,
        key: &EquationKey,
        conns: &[crate::connections::Connection],
        backend: &dyn crate::fluid::FluidBackend,
    ) -> Option<f64> {
        self.base.eval_residual(key, conns, backend)
    }
    fn dependents(&self, key: &EquationKey) -> Vec<(crate::connections::ConnId, Quantity)> {
        self.base.dependents(key)
    }
    fn comp_vars(&self) -> Vec<CompVar> {
        self.base.comp_vars()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::components::CompId;
    use crate::fluid::MockFluidBackend;

    #[test]
    fn power_bus_energy_balance() {
        let mut bus = PowerBus::new(CompId(0), "pbus");
        bus.base.add_e_inl(1000.0);
        bus.base.add_e_outl(800.0);
        bus.base.add_e_outl(200.0);
        let b = MockFluidBackend::new();
        let r = bus.eval_residual(&EquationKey::EnergyBalance, &[], &b).unwrap();
        assert!(r.abs() < 1e-9);
    }

    #[test]
    fn generator_eta_func() {
        let mut g = Generator::new(CompId(0), "gen");
        g.set_e_in(1000.0);
        g.set_eta(0.95);
        g.set_e_out(950.0);
        let b = MockFluidBackend::new();
        let r = g.eval_residual(&EquationKey::EtaFunc, &[], &b).unwrap();
        assert!(r.abs() < 1e-9);
    }

    #[test]
    fn generator_delta_power() {
        let mut g = Generator::new(CompId(0), "gen");
        g.set_e_in(1000.0);
        g.set_e_out(950.0);
        g.set_delta_power(50.0);
        let b = MockFluidBackend::new();
        let r = g.eval_residual(&EquationKey::DeltaPower, &[], &b).unwrap();
        assert!(r.abs() < 1e-9);
    }
}
