//! The [`SimpleHeatExchanger`] component.
//!
//! Mirrors `tespy.components.heat_transfer.SimpleHeatExchanger` for Phase 1.
//! A single-pass heat exchanger contributes the structural equations plus the
//! energy balance (heat transfer `Q`) and the pressure-ratio equation.
//!
//! Equations (SI units):
//! - mass flow equality: `m_in - m_out = 0`
//! - fluid equality: `x_in - x_out = 0` (per fluid)
//! - energy balance: `Q - m_in * (h_out - h_in) = 0`
//! - pressure ratio (when set): `p_out - pr * p_in = 0`

use super::base::{Component, ComponentBase, CompId, CompVar, EquationKey};
use crate::connections::Connection;
use crate::data::SimpleDataContainer;
use crate::fluid::FluidBackend;

/// A simple (single-pass) heat exchanger.
#[derive(Debug, Clone)]
pub struct SimpleHeatExchanger {
    pub base: ComponentBase,
    /// Pressure ratio `p_out / p_in` (dimensionless, optional).
    pub pr: Option<f64>,
    /// Heat transfer rate, W (solver variable or set).
    pub q: f64,
}

impl SimpleHeatExchanger {
    /// Create a simple heat exchanger.
    pub fn new(id: CompId, label: &str) -> Self {
        let mut base = ComponentBase::new(id, label);
        base.params.set(
            "pr",
            SimpleDataContainer::with_value(f64::NAN, f64::NAN, None),
        );
        base.params.set(
            "Q",
            SimpleDataContainer::with_value(f64::NAN, f64::NAN, None),
        );
        SimpleHeatExchanger {
            base,
            pr: None,
            q: f64::NAN,
        }
    }

    /// Set the pressure ratio.
    pub fn set_pr(&mut self, pr: f64) {
        self.pr = Some(pr);
        self.base.params.set(
            "pr",
            SimpleDataContainer::with_value(pr, pr, None),
        );
    }

    /// Set the heat transfer rate.
    pub fn set_q(&mut self, q: f64) {
        self.q = q;
        self.base.heat = Some(q);
        self.base.params.set(
            "Q",
            SimpleDataContainer::with_value(q, q, None),
        );
    }
}

impl Component for SimpleHeatExchanger {
    fn base(&self) -> &ComponentBase {
        &self.base
    }
    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base
    }
    fn kind(&self) -> &str {
        "SimpleHeatExchanger"
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
    fn as_any_mut(&mut self) -> &mut dyn std::any::Any {
        self
    }

    fn comp_vars(&self) -> Vec<CompVar> {
        vec![CompVar::Heat]
    }

    fn equation_keys(&self) -> Vec<EquationKey> {
        let mut keys = vec![
            EquationKey::MassFlowEquality,
            EquationKey::FluidEquality,
            EquationKey::EnergyBalance,
        ];
        if self.pr.is_some() {
            keys.push(EquationKey::PressureRatio);
        }
        keys
    }

    fn eval_residual(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        _backend: &dyn FluidBackend,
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
                // Q - m_in * (h_out - h_in) = 0
                Some(self.comp_var_value(CompVar::Heat) - m_in * (h_out - h_in))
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
                Some((CompVar::Heat, 1.0)),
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

    #[test]
    fn hx_energy_balance_and_pressure_ratio() {
        let mut hx = SimpleHeatExchanger::new(CompId(0), "hx");
        hx.set_pr(0.98);
        hx.set_q(-1000.0);
        let mut inc = Connection::new(ConnectionBase::new(
            ConnId(0), "inc", (CompId(1), "out1".into()), (CompId(0), "in1".into()),
        ));
        inc.base_mut().m = 1.0;
        inc.base_mut().p = 3e5;
        inc.base_mut().h = 400e3;
        inc.base_mut().fluid = crate::data::FluidComposition::from_map(&[("water".to_string(), 1.0)]);
        let mut outg = Connection::new(ConnectionBase::new(
            ConnId(1), "outg", (CompId(0), "out1".into()), (CompId(2), "in1".into()),
        ));
        outg.base_mut().m = 1.0;
        outg.base_mut().p = 2.94e5;
        outg.base_mut().h = 399e3;
        outg.base_mut().fluid = crate::data::FluidComposition::from_map(&[("water".to_string(), 1.0)]);
        hx.base.inl.push(ConnId(0));
        hx.base.outl.push(ConnId(1));

        let b = MockFluidBackend::new();
        let conns = vec![inc, outg];
        let r = hx.eval_residual(&EquationKey::EnergyBalance, &conns, &b);
        // Q - m*(h_out - h_in) = -1000 - 1*(399e3 - 400e3) = -1000 + 1000 = 0
        assert_eq!(r, Some(0.0));
        let r = hx.eval_residual(&EquationKey::PressureRatio, &conns, &b);
        assert!(r.unwrap().abs() < 1e-3);
    }
}
