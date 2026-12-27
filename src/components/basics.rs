//! `Source`, `Sink` and `SubsystemInterface` — the boundary and
//! interfacing components of a network.
//!
//! A [`Source`] provides a stream (a single fluid outlet); a [`Sink`]
//! receives a stream (a single fluid inlet). Neither contributes equations:
//! the stream state is specified on the connection itself. They exist so the
//! network graph has explicit boundary nodes, mirroring TESPy.
//!
//! A [`SubsystemInterface`] connects a subsystem to the surrounding network
//! by imposing equality of pressure, enthalpy, power and heat between the
//! paired fluid/power/heat interfacing ports.

use super::base::{Component, ComponentBase, CompId, EquationKey};
use crate::connections::{ConnId, Connection};
use crate::data::SimpleDataContainer;
use crate::fluid::FluidBackend;
use crate::units::Quantity;

/// A source: a single fluid outlet port.
#[derive(Debug, Clone)]
pub struct Source {
    pub base: ComponentBase,
}

impl Source {
    /// Create a source with the given handle and label.
    pub fn new(id: CompId, label: &str) -> Self {
        Source {
            base: ComponentBase::new(id, label),
        }
    }
}

impl Component for Source {
    fn base(&self) -> &ComponentBase {
        &self.base
    }
    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base
    }
    fn kind(&self) -> &str {
        "Source"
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
    fn dependents(&self, _key: &EquationKey) -> Vec<(ConnId, crate::units::Quantity)> {
        Vec::new()
    }
}

/// A sink: a single fluid inlet port.
#[derive(Debug, Clone)]
pub struct Sink {
    pub base: ComponentBase,
}

impl Sink {
    /// Create a sink with the given handle and label.
    pub fn new(id: CompId, label: &str) -> Self {
        Sink {
            base: ComponentBase::new(id, label),
        }
    }
}

impl Component for Sink {
    fn base(&self) -> &ComponentBase {
        &self.base
    }
    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base
    }
    fn kind(&self) -> &str {
        "Sink"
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
    fn dependents(&self, _key: &EquationKey) -> Vec<(ConnId, crate::units::Quantity)> {
        Vec::new()
    }
}

/// An interface between a subsystem and the surrounding network.
///
/// Ports: `in1..inN`/`out1..outN` fluid interfacing connections,
/// `power_in1..`/`power_out1..` power interfacing connections, and
/// `heat_in1..`/`heat_out1..` heat interfacing connections. The numbers of
/// fluid, power and heat interfacing connections are configurable via the
/// `num_inter`, `num_power_inter` and `num_heat_inter` parameters.
#[derive(Debug, Clone)]
pub struct SubsystemInterface {
    pub base: ComponentBase,
    pub num_inter: usize,
    pub num_power_inter: usize,
    pub num_heat_inter: usize,
}

impl SubsystemInterface {
    /// Create a subsystem interface with the given port counts.
    pub fn new(id: CompId, label: &str, num_inter: usize, num_power_inter: usize, num_heat_inter: usize) -> Self {
        let mut base = ComponentBase::new(id, label);
        base.params.set("num_inter", SimpleDataContainer::with_value(num_inter as f64, num_inter as f64, None));
        base.params.set("num_power_inter", SimpleDataContainer::with_value(num_power_inter as f64, num_power_inter as f64, None));
        base.params.set("num_heat_inter", SimpleDataContainer::with_value(num_heat_inter as f64, num_heat_inter as f64, None));
        SubsystemInterface { base, num_inter, num_power_inter, num_heat_inter }
    }

    /// The structure-matrix residual: for each pair of equal-valued
    /// variables (pressure, enthalpy, power, heat) the paired-port difference,
    /// scalarized as the max absolute difference.
    fn pair_residual(
        pairs: &[(ConnId, ConnId)],
        conns: &[Connection],
        get: impl Fn(&Connection) -> f64,
    ) -> f64 {
        let mut max_abs: f64 = 0.0;
        for (i, o) in pairs {
            let r = get(&conns[i.0]) - get(&conns[o.0]);
            max_abs = max_abs.max(r.abs());
        }
        max_abs
    }

    fn fluid_pairs(&self) -> Vec<(ConnId, ConnId)> {
        self.base.inl.iter().zip(self.base.outl.iter()).map(|(i, o)| (*i, *o)).collect()
    }
    fn power_pairs(&self) -> Vec<(ConnId, ConnId)> {
        self.base.power_inl.iter().zip(self.base.power_outl.iter()).map(|(i, o)| (*i, *o)).collect()
    }
    fn heat_pairs(&self) -> Vec<(ConnId, ConnId)> {
        self.base.heat_inl.iter().zip(self.base.heat_outl.iter()).map(|(i, o)| (*i, *o)).collect()
    }
}

impl Component for SubsystemInterface {
    fn base(&self) -> &ComponentBase {
        &self.base
    }
    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base
    }
    fn kind(&self) -> &str {
        "SubsystemInterface"
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
    fn as_any_mut(&mut self) -> &mut dyn std::any::Any {
        self
    }
    fn equation_keys(&self) -> Vec<EquationKey> {
        let mut keys = Vec::new();
        if self.num_inter > 0 {
            keys.push(EquationKey::MassFlowEquality);
            keys.push(EquationKey::PressureEqualityConstraint);
            keys.push(EquationKey::EnthalpyEqualityConstraint);
        }
        if self.num_power_inter > 0 {
            keys.push(EquationKey::PowerEqualityConstraint);
        }
        if self.num_heat_inter > 0 {
            keys.push(EquationKey::HeatEqualityConstraint);
        }
        keys
    }
    fn eval_residual(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        _backend: &dyn FluidBackend,
    ) -> Option<f64> {
        match key {
            EquationKey::MassFlowEquality => {
                Some(Self::pair_residual(&self.fluid_pairs(), conns, |c| c.base().m))
            }
            EquationKey::PressureEqualityConstraint => {
                Some(Self::pair_residual(&self.fluid_pairs(), conns, |c| c.base().p))
            }
            EquationKey::EnthalpyEqualityConstraint => {
                Some(Self::pair_residual(&self.fluid_pairs(), conns, |c| c.base().h))
            }
            EquationKey::PowerEqualityConstraint => {
                Some(Self::pair_residual(&self.power_pairs(), conns, |c| c.base().m))
            }
            EquationKey::HeatEqualityConstraint => {
                Some(Self::pair_residual(&self.heat_pairs(), conns, |c| c.base().m))
            }
            _ => None,
        }
    }
    fn eval_residuals(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        _backend: &dyn FluidBackend,
    ) -> Vec<f64> {
        match key {
            EquationKey::MassFlowEquality => self
                .fluid_pairs()
                .into_iter()
                .map(|(i, o)| conns[i.0].base().m - conns[o.0].base().m)
                .collect(),
            EquationKey::PressureEqualityConstraint => self
                .fluid_pairs()
                .into_iter()
                .map(|(i, o)| conns[i.0].base().p - conns[o.0].base().p)
                .collect(),
            EquationKey::EnthalpyEqualityConstraint => self
                .fluid_pairs()
                .into_iter()
                .map(|(i, o)| conns[i.0].base().h - conns[o.0].base().h)
                .collect(),
            _ => Vec::new(),
        }
    }
    fn dependents(&self, key: &EquationKey) -> Vec<(ConnId, Quantity)> {
        let mut v = Vec::new();
        for (i, o) in self.fluid_pairs() {
            match key {
                EquationKey::MassFlowEquality => {
                    v.push((i, Quantity::MassFlow));
                    v.push((o, Quantity::MassFlow));
                }
                EquationKey::PressureEqualityConstraint => {
                    v.push((i, Quantity::Pressure));
                    v.push((o, Quantity::Pressure));
                }
                EquationKey::EnthalpyEqualityConstraint => {
                    v.push((i, Quantity::Enthalpy));
                    v.push((o, Quantity::Enthalpy));
                }
                _ => {}
            }
        }
        for (i, o) in self.power_pairs() {
            if *key == EquationKey::PowerEqualityConstraint {
                v.push((i, Quantity::MassFlow));
                v.push((o, Quantity::MassFlow));
            }
        }
        for (i, o) in self.heat_pairs() {
            if *key == EquationKey::HeatEqualityConstraint {
                v.push((i, Quantity::MassFlow));
                v.push((o, Quantity::MassFlow));
            }
        }
        v
    }
}

/// External interface handles returned when mounting a reusable [`Subsystem`]
/// into a [`crate::solver::Network`].
#[derive(Debug, Clone)]
pub struct SubsystemPorts {
    /// Inlet interface component handle (external streams connect into `in1..inN`).
    pub inlet: CompId,
    /// Outlet interface component handle (external streams leave from `out1..outN`).
    pub outlet: CompId,
    /// Internal component handles created by the subsystem.
    pub components: Vec<CompId>,
    /// Internal connection handles created by the subsystem.
    pub connections: Vec<ConnId>,
}

/// Reusable composite sub-network trait (mirrors `tespy.components.subsystem.Subsystem`).
///
/// Implement `build()` to instantiate internal components, connections, and
/// boundary [`SubsystemInterface`]s inside any [`crate::solver::Network`].
pub trait Subsystem {
    /// Human-readable label prefix for components created by this subsystem.
    fn label(&self) -> &str;
    /// Build the subsystem inside `nw` and return its external interface handles.
    fn build(&self, nw: &mut crate::solver::Network) -> SubsystemPorts;
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn source_has_no_equations() {
        let s = Source::new(CompId(0), "src");
        assert_eq!(s.kind(), "Source");
        assert!(s.equation_keys().is_empty());
    }

    #[test]
    fn sink_has_no_equations() {
        let s = Sink::new(CompId(1), "snk");
        assert_eq!(s.kind(), "Sink");
        assert!(s.equation_keys().is_empty());
    }
}
