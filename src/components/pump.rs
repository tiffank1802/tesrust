//! The [`Pump`] component.
//!
//! Mirrors `tespy.components.turbomachinery.Pump` for the Phase-1 vertical
//! slice. Contributes the mandatory structural equations (mass-flow and fluid
//! equality) plus the energy balance and the isentropic-efficiency equation.
//!
//! Equations (SI units):
//! - mass flow equality: `m_in - m_out = 0`
//! - fluid equality: `x_in - x_out = 0` (per fluid)
//! - energy balance: `P - m_in * (h_out - h_in) = 0`
//! - isentropic efficiency:
//!   `(h_out - h_in) * eta_s - (h_out_s - h_in) = 0`
//!   where `h_out_s = isentropic(p_in, h_in, p_out)`.

use super::base::{Component, ComponentBase, CompId, CompVar, EquationKey};
use crate::connections::Connection;
use crate::data::SimpleDataContainer;
use crate::fluid::FluidBackend;
use crate::fluid::MixingRule;

/// A pump: one fluid inlet, one fluid outlet, optional power connector.
#[derive(Debug, Clone)]
pub struct Pump {
    pub base: ComponentBase,
    /// Isentropic efficiency (dimensionless).
    pub eta_s: f64,
    /// Power input, W (solver variable or set).
    pub power: f64,
}

impl Pump {
    /// Create a pump with the given handle and label.
    pub fn new(id: CompId, label: &str) -> Self {
        let mut base = ComponentBase::new(id, label);
        base.params.set(
            "eta_s",
            SimpleDataContainer::with_value(f64::NAN, f64::NAN, None),
        );
        base.params.set(
            "P",
            SimpleDataContainer::with_value(f64::NAN, f64::NAN, None),
        );
        Pump {
            base,
            eta_s: f64::NAN,
            power: f64::NAN,
        }
    }

    /// Set the isentropic efficiency.
    pub fn set_eta_s(&mut self, eta_s: f64) {
        self.eta_s = eta_s;
        self.base.params.set(
            "eta_s",
            SimpleDataContainer::with_value(eta_s, eta_s, None),
        );
    }

    /// Set the power.
    pub fn set_power(&mut self, power: f64) {
        self.power = power;
        self.base.power = Some(power);
        self.base.params.set(
            "P",
            SimpleDataContainer::with_value(power, power, None),
        );
    }
}

impl Component for Pump {
    fn base(&self) -> &ComponentBase {
        &self.base
    }
    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base
    }
    fn kind(&self) -> &str {
        "Pump"
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
    fn as_any_mut(&mut self) -> &mut dyn std::any::Any {
        self
    }

    fn equation_keys(&self) -> Vec<EquationKey> {
        vec![
            EquationKey::MassFlowEquality,
            EquationKey::FluidEquality,
            EquationKey::EnergyBalance,
            EquationKey::IsentropicEfficiency,
        ]
    }

    fn comp_vars(&self) -> Vec<CompVar> {
        vec![CompVar::Power]
    }

    fn eval_residual(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        backend: &dyn FluidBackend,
    ) -> Option<f64> {
        let i = self.base.inlet()?;
        let o = self.base.outlet()?;
        let ci = &conns[i.0];
        let co = &conns[o.0];
        let m_in = ci.base().m;
        let m_out = co.base().m;
        let h_in = ci.base().h;
        let h_out = co.base().h;
        let p_in = ci.base().p;
        let p_out = co.base().p;

        match key {
            EquationKey::MassFlowEquality => Some(m_in - m_out),
            EquationKey::FluidEquality => {
                // Sum of squared mass-fraction differences across fluids.
                let n = ci.base().fluid.mass_fractions.len().max(1);
                let mut sum = 0.0;
                for k in 0..n {
                    let xi = ci.base().fluid.mass_fractions.get(k).copied().unwrap_or(0.0);
                    let xo = co.base().fluid.mass_fractions.get(k).copied().unwrap_or(0.0);
                    sum += (xi - xo).abs();
                }
                Some(sum)
            }
            EquationKey::EnergyBalance => {
                // P - m_in * (h_out - h_in) = 0
                Some(self.comp_var_value(CompVar::Power) - m_in * (h_out - h_in))
            }
            EquationKey::IsentropicEfficiency => {
                let fluid = ci.base().fluid.fluids.first()?;
                let rule = MixingRule::IDEAL_COND;
                let h_out_s = backend
                    .isentropic(fluid, p_in, h_in, p_out, rule)
                    .ok()?;
                Some((h_out - h_in) * self.eta_s - (h_out_s - h_in))
            }
            _ => None,
        }
    }

    fn dependents(
        &self,
        key: &EquationKey,
    ) -> Vec<(crate::connections::ConnId, crate::units::Quantity)> {
        let i = self.base.inlet();
        let o = self.base.outlet();
        match key {
            EquationKey::MassFlowEquality => {
                let mut v = Vec::new();
                if let Some(i) = i {
                    v.push((i, crate::units::Quantity::MassFlow));
                }
                if let Some(o) = o {
                    v.push((o, crate::units::Quantity::MassFlow));
                }
                v
            }
            EquationKey::FluidEquality => Vec::new(),
            EquationKey::EnergyBalance => {
                let mut v = Vec::new();
                if let Some(i) = i {
                    v.push((i, crate::units::Quantity::MassFlow));
                    v.push((i, crate::units::Quantity::Enthalpy));
                }
                if let Some(o) = o {
                    v.push((o, crate::units::Quantity::Enthalpy));
                }
                v
            }
            EquationKey::IsentropicEfficiency => {
                let mut v = Vec::new();
                if let Some(i) = i {
                    v.push((i, crate::units::Quantity::Pressure));
                    v.push((i, crate::units::Quantity::Enthalpy));
                }
                if let Some(o) = o {
                    v.push((o, crate::units::Quantity::Pressure));
                    v.push((o, crate::units::Quantity::Enthalpy));
                }
                v
            }
            _ => Vec::new(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::components::CompId;
    use crate::connections::{ConnId, Connection, ConnectionBase};
    use crate::fluid::MockFluidBackend;

    fn make_pump_network() -> (Pump, Vec<Connection>) {
        let pump = Pump::new(CompId(1), "pump");
        let mut pump = pump;
        let mut inc = Connection::new(ConnectionBase::new(
            ConnId(0),
            "inc",
            (CompId(0), "out1".into()),
            (CompId(1), "in1".into()),
        ));
        inc.base_mut().m = 1.0;
        inc.base_mut().p = 1e5;
        inc.base_mut().h = 84006.05;
        inc.base_mut().fluid = crate::data::FluidComposition::from_map(&[
            ("water".to_string(), 1.0),
        ]);
        let mut outg = Connection::new(ConnectionBase::new(
            ConnId(1),
            "outg",
            (CompId(1), "out1".into()),
            (CompId(2), "in1".into()),
        ));
        outg.base_mut().m = 1.0;
        outg.base_mut().p = 5e5;
        outg.base_mut().h = 300000.0;
        outg.base_mut().fluid = crate::data::FluidComposition::from_map(&[
            ("water".to_string(), 1.0),
        ]);
        pump.base.inl.push(ConnId(0));
        pump.base.outl.push(ConnId(1));
        (pump, vec![inc, outg])
    }

    #[test]
    fn mass_flow_residual_zero_when_equal() {
        let (pump, conns) = make_pump_network();
        let b = MockFluidBackend::new();
        let r = pump.eval_residual(&EquationKey::MassFlowEquality, &conns, &b);
        assert_eq!(r, Some(0.0));
    }

    #[test]
    fn energy_balance_residual() {
        let (mut pump, conns) = make_pump_network();
        pump.set_power(500.0);
        let b = MockFluidBackend::new();
        // P - m*(h_out - h_in) = 500 - 1*(300000 - 84006) = large negative
        let r = pump.eval_residual(&EquationKey::EnergyBalance, &conns, &b);
        assert!(r.is_some());
        let r = r.unwrap();
        assert!((r - (500.0 - 1.0 * (300000.0 - 84006.05))).abs() < 1e-6);
    }

    #[test]
    fn isentropic_efficiency_residual_form() {
        let (pump, conns) = make_pump_network();
        let b = MockFluidBackend::new();
        let r = pump.eval_residual(&EquationKey::IsentropicEfficiency, &conns, &b);
        assert!(r.is_some());
    }
}
