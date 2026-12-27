//! The [`CycleCloser`] component.
//!
//! Mirrors `tespy.components.basics.CycleCloser` for Phase 1. A cycle closer
//! closes a loop: it imposes mass-flow, fluid, pressure and enthalpy equality
//! between its inlet and outlet, so the stream leaving the loop returns to the
//! loop start unchanged.
//!
//! Equations (SI units):
//! - mass flow equality: `m_out - m_in = 0`
//! - fluid equality: `x_out - x_in = 0` (per fluid)
//! - pressure equality: `p_out - p_in = 0`
//! - enthalpy equality: `h_out - h_in = 0`

use super::base::{Component, ComponentBase, CompId, EquationKey};
use crate::connections::Connection;
use crate::fluid::FluidBackend;

/// A cycle closer: one fluid inlet, one fluid outlet, closing a loop.
#[derive(Debug, Clone)]
pub struct CycleCloser {
    pub base: ComponentBase,
}

impl CycleCloser {
    /// Create a cycle closer with the given handle and label.
    pub fn new(id: CompId, label: &str) -> Self {
        CycleCloser {
            base: ComponentBase::new(id, label),
        }
    }
}

impl Component for CycleCloser {
    fn base(&self) -> &ComponentBase {
        &self.base
    }
    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base
    }
    fn kind(&self) -> &str {
        "CycleCloser"
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
    fn as_any_mut(&mut self) -> &mut dyn std::any::Any {
        self
    }

    fn equation_keys(&self) -> Vec<EquationKey> {
        // In TESPy, CycleCloser intentionally omits mass_flow and fluid
        // constraints so closed loops are not over-determined.
        vec![
            EquationKey::EnergyBalance,
            EquationKey::PressureRatio,
        ]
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
            EquationKey::MassFlowEquality => Some(m_out - m_in),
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
            // CycleCloser energy balance is the enthalpy equality.
            EquationKey::EnergyBalance => Some(h_out - h_in),
            // CycleCloser pressure equation is the pressure equality.
            EquationKey::PressureRatio => Some(p_out - p_in),
            _ => None,
        }
    }

    fn eval_jacobian_row(
        &self,
        key: &EquationKey,
        _conns: &[Connection],
        _backend: &dyn FluidBackend,
    ) -> Option<super::base::AnalyticJacobianRow> {
        use crate::units::Quantity;
        let i = self.base.inlet()?;
        let o = self.base.outlet()?;
        match key {
            EquationKey::EnergyBalance => {
                Some((vec![(i, Quantity::Enthalpy, -1.0), (o, Quantity::Enthalpy, 1.0)], None))
            }
            EquationKey::PressureRatio => {
                Some((vec![(i, Quantity::Pressure, -1.0), (o, Quantity::Pressure, 1.0)], None))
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
    fn cycle_closer_equalities() {
        let mut cc = CycleCloser::new(CompId(0), "cycle");
        let mut inc = Connection::new(ConnectionBase::new(
            ConnId(0), "inc", (CompId(3), "out1".into()), (CompId(0), "in1".into()),
        ));
        inc.base_mut().m = 0.05;
        inc.base_mut().p = 3.42e5;
        inc.base_mut().h = 406.26e3;
        inc.base_mut().fluid = crate::data::FluidComposition::from_map(&[("R134a".to_string(), 1.0)]);
        let mut outg = Connection::new(ConnectionBase::new(
            ConnId(1), "outg", (CompId(0), "out1".into()), (CompId(4), "in1".into()),
        ));
        outg.base_mut().m = 0.05;
        outg.base_mut().p = 3.42e5;
        outg.base_mut().h = 406.26e3;
        outg.base_mut().fluid = crate::data::FluidComposition::from_map(&[("R134a".to_string(), 1.0)]);
        cc.base.inl.push(ConnId(0));
        cc.base.outl.push(ConnId(1));

        let b = MockFluidBackend::new();
        let conns = vec![inc, outg];
        let r = cc.eval_residual(&EquationKey::MassFlowEquality, &conns, &b);
        assert_eq!(r, Some(0.0));
        let r = cc.eval_residual(&EquationKey::EnergyBalance, &conns, &b);
        assert_eq!(r, Some(0.0));
        let r = cc.eval_residual(&EquationKey::PressureRatio, &conns, &b);
        assert_eq!(r, Some(0.0));
    }
}
