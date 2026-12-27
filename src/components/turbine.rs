//! The [`Turbine`] component.
//!
//! Mirrors `tespy.components.turbomachinery.Turbine` for Phase 1. A turbine
//! expands a fluid: it contributes the structural equations, the energy balance
//! and the isentropic-efficiency equation, plus the pressure-ratio equation.
//!
//! Equations (SI units):
//! - mass flow equality: `m_in - m_out = 0`
//! - fluid equality: `x_in - x_out = 0` (per fluid)
//! - energy balance: `P - m_in * (h_out - h_in) = 0`
//! - isentropic efficiency:
//!   `(h_out - h_in) * eta_s - (h_out_s - h_in) = 0`
//! - pressure ratio (when set): `p_out - pr * p_in = 0`

use super::base::{Component, ComponentBase, CompId, CompVar, EquationKey};
use super::turbomachinery::stodola_cone_const;
use crate::characteristics::CharLine;
use crate::connections::Connection;
use crate::data::SimpleDataContainer;
use crate::fluid::{FluidBackend, MixingRule};

/// A turbine: one fluid inlet, one fluid outlet, optional power connector.
#[derive(Debug, Clone)]
pub struct Turbine {
    pub base: ComponentBase,
    /// Isentropic efficiency (dimensionless).
    pub eta_s: f64,
    /// Pressure ratio `p_out / p_in` (dimensionless, optional).
    pub pr: Option<f64>,
    /// Optional Stodola's cone-law constant for offdesign.
    pub cone: Option<f64>,
    /// Optional isentropic efficiency characteristic curve `eta_s = eta_s_design * f(m / m_design)`.
    pub eta_s_char: Option<CharLine>,
    /// Design isentropic efficiency used with `eta_s_char`.
    pub eta_s_design: f64,
    /// Design mass flow rate used with `eta_s_char`, kg/s.
    pub m_design: f64,
    /// Power output, W.
    pub power: f64,
}

impl Turbine {
    /// Create a turbine with the given handle and label.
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
        Turbine {
            base,
            eta_s: f64::NAN,
            pr: None,
            cone: None,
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

    /// Set Stodola's cone-law constant (activates [`EquationKey::ConeLaw`]).
    pub fn set_cone(&mut self, cone: f64) {
        self.cone = Some(cone);
        self.base.params.set(
            "cone",
            SimpleDataContainer::with_value(cone, cone, None),
        );
    }

    /// Compute Stodola's cone-law constant from the current connected state.
    pub fn calc_cone_const(&self, conns: &[Connection], backend: &dyn FluidBackend) -> Option<f64> {
        let i = &conns[self.base.inlet()?.0];
        let o = &conns[self.base.outlet()?.0];
        stodola_cone_const(i, o, backend)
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

impl Component for Turbine {
    fn base(&self) -> &ComponentBase {
        &self.base
    }
    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base
    }
    fn kind(&self) -> &str {
        "Turbine"
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
    fn as_any_mut(&mut self) -> &mut dyn std::any::Any {
        self
    }

    fn comp_vars(&self) -> Vec<CompVar> {
        vec![CompVar::Power]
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
        if self.cone.is_some() {
            keys.push(EquationKey::ConeLaw);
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
                Some((h_out - h_in) - (h_out_s - h_in) * self.eta_s)
            }
            EquationKey::EtaSChar => {
                let line = self.eta_s_char.as_ref()?;
                let fluid = ci.base().fluid.fluids.first()?;
                let h_out_s = backend
                    .isentropic(fluid, p_in, h_in, p_out, MixingRule::IDEAL_COND)
                    .ok()?;
                let f = line.evaluate(m_in / self.m_design.max(1e-12)).ok()?;
                let eta_eff = (self.eta_s_design * f).clamp(0.05, 1.0);
                Some((h_out - h_in) - (h_out_s - h_in) * eta_eff)
            }
            EquationKey::PressureRatio => {
                let pr = self.pr?;
                Some(p_out - pr * p_in)
            }
            EquationKey::ConeLaw => {
                let cone = self.cone?;
                let c_cur = stodola_cone_const(ci, co, backend)?;
                Some(c_cur - cone)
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
            EquationKey::ConeLaw => {
                let mut v = Vec::new();
                if let Some(i) = i {
                    v.push((i, crate::units::Quantity::MassFlow));
                    v.push((i, crate::units::Quantity::Pressure));
                    v.push((i, crate::units::Quantity::Enthalpy));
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
    fn turbine_pressure_ratio_and_eta_s() {
        let mut tb = Turbine::new(CompId(0), "turbine");
        tb.set_eta_s(0.85);
        tb.set_pr(0.1);
        let mut inc = Connection::new(ConnectionBase::new(
            ConnId(0), "inc", (CompId(1), "out1".into()), (CompId(0), "in1".into()),
        ));
        inc.base_mut().m = 1.0;
        inc.base_mut().p = 10e5;
        inc.base_mut().h = 3500e3;
        inc.base_mut().fluid = crate::data::FluidComposition::from_map(&[("water".to_string(), 1.0)]);
        let mut outg = Connection::new(ConnectionBase::new(
            ConnId(1), "outg", (CompId(0), "out1".into()), (CompId(2), "in1".into()),
        ));
        outg.base_mut().m = 1.0;
        outg.base_mut().p = 1e5;
        outg.base_mut().h = 2500e3;
        outg.base_mut().fluid = crate::data::FluidComposition::from_map(&[("water".to_string(), 1.0)]);
        tb.base.inl.push(ConnId(0));
        tb.base.outl.push(ConnId(1));

        let b = MockFluidBackend::new();
        let conns = vec![inc, outg];
        let r = tb.eval_residual(&EquationKey::PressureRatio, &conns, &b);
        assert_eq!(r, Some(0.0));
        let r = tb.eval_residual(&EquationKey::IsentropicEfficiency, &conns, &b);
        assert!(r.is_some());
    }
}
