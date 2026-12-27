//! The [`Valve`] component.
//!
//! Mirrors `tespy.components.basics.Valve` for Phase 1. A valve is an
//! isenthalpic throttling device: it contributes the structural equations plus
//! the enthalpy-equality and pressure-ratio equations.
//!
//! Equations (SI units):
//! - mass flow equality: `m_in - m_out = 0`
//! - fluid equality: `x_in - x_out = 0` (per fluid)
//! - enthalpy equality: `h_out - h_in = 0`
//! - pressure ratio (when set): `p_out - pr * p_in = 0`

use std::f64::consts::PI;

use super::base::{Component, ComponentBase, CompId, EquationKey};
use super::pipe::mean_specific_volume;
use crate::connections::Connection;
use crate::data::SimpleDataContainer;
use crate::fluid::FluidBackend;

/// A valve: one fluid inlet, one fluid outlet.
#[derive(Debug, Clone)]
pub struct Valve {
    pub base: ComponentBase,
    /// Pressure ratio `p_out / p_in` (dimensionless, optional).
    pub pr: Option<f64>,
    /// Hydraulic resistance factor `zeta` (TESPy convention, optional).
    pub zeta: Option<f64>,
}

impl Valve {
    /// Create a valve with the given handle and label.
    pub fn new(id: CompId, label: &str) -> Self {
        let mut base = ComponentBase::new(id, label);
        base.params.set(
            "pr",
            SimpleDataContainer::with_value(f64::NAN, f64::NAN, None),
        );
        base.params.set(
            "zeta",
            SimpleDataContainer::with_value(f64::NAN, f64::NAN, None),
        );
        Valve {
            base,
            pr: None,
            zeta: None,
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

    /// Clear the pressure ratio (e.g. when switching to `zeta` in offdesign).
    pub fn clear_pr(&mut self) {
        self.pr = None;
    }

    /// Set the hydraulic resistance coefficient `zeta`.
    pub fn set_zeta(&mut self, zeta: f64) {
        self.zeta = Some(zeta);
        self.base.params.set(
            "zeta",
            SimpleDataContainer::with_value(zeta, zeta, None),
        );
    }

    /// Compute `zeta` at the current operating state.
    pub fn calc_zeta(&self, conns: &[Connection], backend: &dyn FluidBackend) -> Option<f64> {
        let i = &conns[self.base.inlet()?.0];
        let o = &conns[self.base.outlet()?.0];
        let v_mean = mean_specific_volume(i, o, backend)?;
        let m = i.base().m;
        let denom = 8.0 * m * m.abs() * v_mean / (PI * PI);
        if denom.abs() < 1e-30 {
            return None;
        }
        Some((i.base().p - o.base().p) / denom)
    }
}

impl Component for Valve {
    fn base(&self) -> &ComponentBase {
        &self.base
    }
    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base
    }
    fn kind(&self) -> &str {
        "Valve"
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
        if self.pr.is_some() {
            keys.push(EquationKey::PressureRatio);
        }
        if self.zeta.is_some() {
            keys.push(EquationKey::Zeta);
        }
        keys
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
                let n = ci.base().fluid.mass_fractions.len().max(1);
                let mut sum = 0.0;
                for k in 0..n {
                    let xi = ci.base().fluid.mass_fractions.get(k).copied().unwrap_or(0.0);
                    let xo = co.base().fluid.mass_fractions.get(k).copied().unwrap_or(0.0);
                    sum += (xi - xo).abs();
                }
                Some(sum)
            }
            // Valve energy balance is the isenthalpic constraint.
            EquationKey::EnergyBalance => Some(h_out - h_in),
            EquationKey::PressureRatio => {
                let pr = self.pr?;
                Some(p_out - pr * p_in)
            }
            EquationKey::Zeta => {
                let zeta = self.zeta?;
                let v_mean = mean_specific_volume(ci, co, backend)?;
                let dp = zeta * 8.0 * m_in * m_in.abs() * v_mean / (PI * PI);
                Some((p_in - p_out) - dp)
            }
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
            EquationKey::MassFlowEquality => {
                Some((vec![(i, Quantity::MassFlow, 1.0), (o, Quantity::MassFlow, -1.0)], None))
            }
            EquationKey::EnergyBalance => {
                Some((vec![(i, Quantity::Enthalpy, -1.0), (o, Quantity::Enthalpy, 1.0)], None))
            }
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
            EquationKey::Zeta => {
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
    fn valve_enthalpy_and_pressure_ratio() {
        let mut valve = Valve::new(CompId(0), "valve");
        valve.set_pr(0.3);
        let mut inc = Connection::new(ConnectionBase::new(
            ConnId(0), "inc", (CompId(1), "out1".into()), (CompId(0), "in1".into()),
        ));
        inc.base_mut().m = 1.0;
        inc.base_mut().p = 10e5;
        inc.base_mut().h = 300e3;
        inc.base_mut().fluid = crate::data::FluidComposition::from_map(&[("R134a".to_string(), 1.0)]);
        let mut outg = Connection::new(ConnectionBase::new(
            ConnId(1), "outg", (CompId(0), "out1".into()), (CompId(2), "in1".into()),
        ));
        outg.base_mut().m = 1.0;
        outg.base_mut().p = 3e5;
        outg.base_mut().h = 300e3;
        outg.base_mut().fluid = crate::data::FluidComposition::from_map(&[("R134a".to_string(), 1.0)]);
        valve.base.inl.push(ConnId(0));
        valve.base.outl.push(ConnId(1));

        let b = MockFluidBackend::new();
        let conns = vec![inc, outg];
        let r = valve.eval_residual(&EquationKey::EnergyBalance, &conns, &b);
        assert_eq!(r, Some(0.0));
        let r = valve.eval_residual(&EquationKey::PressureRatio, &conns, &b);
        assert_eq!(r, Some(0.0));
    }
}
