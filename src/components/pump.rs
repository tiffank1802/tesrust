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
use crate::characteristics::CharLine;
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
    /// Optional pressure ratio `p_out / p_in`.
    pub pr: Option<f64>,
    /// Optional isentropic efficiency characteristic curve `eta_s = eta_s_design * f(m / m_design)`.
    pub eta_s_char: Option<CharLine>,
    /// Design isentropic efficiency used with `eta_s_char`.
    pub eta_s_design: f64,
    /// Design mass flow rate used with `eta_s_char`, kg/s.
    pub m_design: f64,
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
            pr: None,
            eta_s_char: None,
            eta_s_design: f64::NAN,
            m_design: 1.0,
            power: f64::NAN,
        }
    }

    /// Set the isentropic efficiency.
    pub fn set_eta_s(&mut self, eta_s: f64) {
        self.eta_s = eta_s;
        self.eta_s_char = None;
        self.base.params.set(
            "eta_s",
            SimpleDataContainer::with_value(eta_s, eta_s, None),
        );
    }

    /// Set the pressure ratio.
    pub fn set_pr(&mut self, pr: f64) {
        self.pr = Some(pr);
        self.base.params.set(
            "pr",
            SimpleDataContainer::with_value(pr, pr, None),
        );
    }

    /// Activate an offdesign `eta_s_char` characteristic curve.
    pub fn set_eta_s_char(&mut self, line: CharLine, eta_s_design: f64, m_design: f64) {
        self.eta_s = f64::NAN;
        self.eta_s_char = Some(line);
        self.eta_s_design = eta_s_design;
        self.m_design = m_design;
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
        let mut keys = vec![
            EquationKey::MassFlowEquality,
            EquationKey::FluidEquality,
            EquationKey::EnergyBalance,
        ];
        if self.eta_s_char.is_some() {
            keys.push(EquationKey::EtaSChar);
        } else {
            keys.push(EquationKey::IsentropicEfficiency);
        }
        if self.pr.is_some() {
            keys.push(EquationKey::PressureRatio);
        }
        keys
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
            EquationKey::EtaSChar => {
                let line = self.eta_s_char.as_ref()?;
                let fluid = ci.base().fluid.fluids.first()?;
                let h_out_s = backend
                    .isentropic(fluid, p_in, h_in, p_out, MixingRule::IDEAL_COND)
                    .ok()?;
                let f = line.evaluate(m_in / self.m_design.max(1e-12)).ok()?;
                let eta_eff = (self.eta_s_design * f).clamp(0.05, 1.0);
                Some((h_out - h_in) * eta_eff - (h_out_s - h_in))
            }
            EquationKey::PressureRatio => {
                let pr = self.pr?;
                Some(p_out - pr * p_in)
            }
            _ => None,
        }
    }

    fn eval_jacobian_row(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        _backend: &dyn FluidBackend,
    ) -> Option<super::base::AnalyticJacobianRow> {
        use crate::units::Quantity;
        let i = self.base.inlet()?;
        let o = self.base.outlet()?;
        let ci = conns[i.0].base();
        let co = conns[o.0].base();
        match key {
            EquationKey::MassFlowEquality => {
                Some((vec![(i, Quantity::MassFlow, 1.0), (o, Quantity::MassFlow, -1.0)], None))
            }
            EquationKey::EnergyBalance => Some((
                vec![
                    (i, Quantity::MassFlow, -(co.h - ci.h)),
                    (i, Quantity::Enthalpy, ci.m),
                    (o, Quantity::Enthalpy, -ci.m),
                ],
                Some((CompVar::Power, 1.0)),
            )),
            EquationKey::PressureRatio => {
                let pr = self.pr?;
                Some((vec![(i, Quantity::Pressure, -pr), (o, Quantity::Pressure, 1.0)], None))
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
            EquationKey::EtaSChar => {
                let mut v = Vec::new();
                if let Some(i) = i {
                    v.push((i, crate::units::Quantity::MassFlow));
                    v.push((i, crate::units::Quantity::Pressure));
                    v.push((i, crate::units::Quantity::Enthalpy));
                }
                if let Some(o) = o {
                    v.push((o, crate::units::Quantity::Pressure));
                    v.push((o, crate::units::Quantity::Enthalpy));
                }
                v
            }
            EquationKey::PressureRatio => {
                let mut v = Vec::new();
                if let Some(i) = i {
                    v.push((i, crate::units::Quantity::Pressure));
                }
                if let Some(o) = o {
                    v.push((o, crate::units::Quantity::Pressure));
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
