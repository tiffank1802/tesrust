//! The [`Pipe`] component.
//!
//! Mirrors `tespy.components.pipes.Pipe`. Contributes the structural equations
//! (`MassFlowEquality`, `FluidEquality`), energy balance (`Q`), and optional
//! pressure-drop / thermal-loss equations:
//! - `pr`: `p_out - pr * p_in = 0`
//! - `zeta`: `(p_in - p_out) - zeta * 8 * m * |m| * v_mean / (pi^2 * D^4) = 0`
//! - `Darcy`: Darcy–Weisbach friction drop via Swamee–Jain (`L`, `D`, `ks`)
//! - `ThermalLoss`: `Q + kA * (T_mean - T_amb) = 0`

use std::f64::consts::PI;

use super::base::{CompId, CompVar, Component, ComponentBase, EquationKey};
use crate::connections::Connection;
use crate::data::SimpleDataContainer;
use crate::fluid::FluidBackend;

/// A pipe: one fluid inlet, one fluid outlet.
#[derive(Debug, Clone)]
pub struct Pipe {
    pub base: ComponentBase,
    /// Pressure ratio `p_out / p_in` (dimensionless, optional).
    pub pr: Option<f64>,
    /// Hydraulic resistance factor `zeta` (TESPy convention, optional).
    pub zeta: Option<f64>,
    /// Pipe length `L`, m (for Darcy–Weisbach).
    pub length: Option<f64>,
    /// Pipe inner diameter `D`, m (for Darcy–Weisbach and `zeta`).
    pub diameter: Option<f64>,
    /// Pipe wall roughness `ks`, m (for Darcy–Weisbach).
    pub roughness: Option<f64>,
    /// Hazen–Williams roughness coefficient `C_hw` (for water pipes).
    pub hazen_williams_c: Option<f64>,
    /// Overall heat-loss conductance `kA`, W/K (for thermal loss).
    pub ka: Option<f64>,
    /// Ambient temperature `Tamb`, K (for thermal loss).
    pub t_amb: Option<f64>,
    /// Heat transfer rate, W (solver variable or set).
    pub q: f64,
}

impl Pipe {
    /// Create a pipe.
    pub fn new(id: CompId, label: &str) -> Self {
        let mut base = ComponentBase::new(id, label);
        for name in ["pr", "Q", "zeta", "L", "D", "ks", "kA", "Tamb"] {
            base.params
                .set(name, SimpleDataContainer::with_value(f64::NAN, f64::NAN, None));
        }
        Pipe {
            base,
            pr: None,
            zeta: None,
            length: None,
            diameter: None,
            roughness: None,
            hazen_williams_c: None,
            ka: None,
            t_amb: None,
            q: f64::NAN,
        }
    }

    /// Set the pressure ratio.
    pub fn set_pr(&mut self, pr: f64) {
        self.pr = Some(pr);
        self.base
            .params
            .set("pr", SimpleDataContainer::with_value(pr, pr, None));
    }

    /// Clear the pressure ratio (e.g. when switching to `zeta` in offdesign).
    pub fn clear_pr(&mut self) {
        self.pr = None;
    }

    /// Set the hydraulic resistance coefficient `zeta` (normalized with `D = 1 m`
    /// unless `diameter` is set).
    pub fn set_zeta(&mut self, zeta: f64) {
        self.zeta = Some(zeta);
        self.base
            .params
            .set("zeta", SimpleDataContainer::with_value(zeta, zeta, None));
    }

    /// Configure Darcy–Weisbach pressure drop (`L` in m, `D` in m, `ks` in m).
    pub fn set_darcy(&mut self, length: f64, diameter: f64, roughness: f64) {
        self.length = Some(length);
        self.diameter = Some(diameter);
        self.roughness = Some(roughness);
        self.base
            .params
            .set("L", SimpleDataContainer::with_value(length, length, None));
        self.base
            .params
            .set("D", SimpleDataContainer::with_value(diameter, diameter, None));
        self.base
            .params
            .set("ks", SimpleDataContainer::with_value(roughness, roughness, None));
    }

    /// Configure Hazen–Williams pressure drop (`L` in m, `D` in m, `c_hw` dimensionless ~100..150).
    pub fn set_hazen_williams(&mut self, length: f64, diameter: f64, c_hw: f64) {
        self.length = Some(length);
        self.diameter = Some(diameter);
        self.hazen_williams_c = Some(c_hw);
        self.base
            .params
            .set("L", SimpleDataContainer::with_value(length, length, None));
        self.base
            .params
            .set("D", SimpleDataContainer::with_value(diameter, diameter, None));
    }

    /// Configure heat loss to ambient: `Q = -kA * (T_mean - T_amb)`.
    pub fn set_thermal_loss(&mut self, ka: f64, t_amb: f64) {
        self.ka = Some(ka);
        self.t_amb = Some(t_amb);
        self.base
            .params
            .set("kA", SimpleDataContainer::with_value(ka, ka, None));
        self.base
            .params
            .set("Tamb", SimpleDataContainer::with_value(t_amb, t_amb, None));
    }

    /// Set the heat transfer rate (W).
    pub fn set_q(&mut self, q: f64) {
        self.q = q;
        self.base.heat = Some(q);
        self.base
            .params
            .set("Q", SimpleDataContainer::with_value(q, q, None));
    }

    /// Compute the hydraulic resistance coefficient `zeta` at the current state.
    pub fn calc_zeta(&self, conns: &[Connection], backend: &dyn FluidBackend) -> Option<f64> {
        let i = &conns[self.base.inlet()?.0];
        let o = &conns[self.base.outlet()?.0];
        let v_mean = mean_specific_volume(i, o, backend)?;
        let m = i.base().m;
        let d = self.diameter.unwrap_or(1.0);
        let denom = 8.0 * m * m.abs() * v_mean / (PI * PI * d.powi(4));
        if denom.abs() < 1e-30 {
            return None;
        }
        Some((i.base().p - o.base().p) / denom)
    }

    /// Compute Darcy–Weisbach friction factor via Hagen–Poiseuille (laminar)
    /// or Swamee–Jain (turbulent).
    pub fn darcy_friction_factor(re: f64, rel_roughness: f64) -> f64 {
        let re_abs = re.abs().max(1.0);
        if re_abs < 2300.0 {
            64.0 / re_abs
        } else {
            let arg = (rel_roughness / 3.7) + (5.74 / re_abs.powf(0.9));
            let log_term = arg.max(1e-15).log10();
            0.25 / (log_term * log_term)
        }
    }
}

/// Mean specific volume `(v_in + v_out) / 2` (m³/kg).
pub(crate) fn mean_specific_volume(
    ci: &Connection,
    co: &Connection,
    backend: &dyn FluidBackend,
) -> Option<f64> {
    let fluid = ci.base().fluid.fluids.first().map(|s| s.as_str())?;
    let vi = backend.t_ph(fluid, ci.base().p, ci.base().h).ok()?.v;
    let vo = backend.t_ph(fluid, co.base().p, co.base().h).ok()?.v;
    if vi.is_finite() && vo.is_finite() && vi > 0.0 && vo > 0.0 {
        Some(0.5 * (vi + vo))
    } else {
        None
    }
}

impl Component for Pipe {
    fn base(&self) -> &ComponentBase {
        &self.base
    }
    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base
    }
    fn kind(&self) -> &str {
        "Pipe"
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
        if self.zeta.is_some() {
            keys.push(EquationKey::Zeta);
        }
        if self.length.is_some() && self.diameter.is_some() && self.roughness.is_some() {
            keys.push(EquationKey::Darcy);
        }
        if self.length.is_some() && self.diameter.is_some() && self.hazen_williams_c.is_some() {
            keys.push(EquationKey::HazenWilliams);
        }
        if self.ka.is_some() && self.t_amb.is_some() {
            keys.push(EquationKey::ThermalLoss);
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
                Some(self.comp_var_value(CompVar::Heat) - m_in * (h_out - h_in))
            }
            EquationKey::PressureRatio => {
                let pr = self.pr?;
                Some(p_out - pr * p_in)
            }
            EquationKey::Zeta => {
                let zeta = self.zeta?;
                let v_mean = mean_specific_volume(ci, co, backend)?;
                let d = self.diameter.unwrap_or(1.0);
                let dp = zeta * 8.0 * m_in * m_in.abs() * v_mean / (PI * PI * d.powi(4));
                Some((p_in - p_out) - dp)
            }
            EquationKey::Darcy => {
                let l = self.length?;
                let d = self.diameter?;
                let ks = self.roughness?;
                let fluid = ci.base().fluid.fluids.first().map(|s| s.as_str())?;
                let v_mean = mean_specific_volume(ci, co, backend)?;
                let mu = backend
                    .viscosity_ph(fluid, 0.5 * (p_in + p_out), 0.5 * (h_in + h_out))
                    .ok()
                    .filter(|v| v.is_finite() && *v > 0.0)
                    .unwrap_or(1e-3);
                let re = (4.0 * m_in.abs()) / (PI * d * mu);
                let lambda = Self::darcy_friction_factor(re, ks / d);
                let dp = lambda * (l / d) * 8.0 * m_in * m_in.abs() * v_mean / (PI * PI * d.powi(4));
                Some((p_in - p_out) - dp)
            }
            EquationKey::HazenWilliams => {
                let l = self.length?;
                let d = self.diameter?;
                let c_hw = self.hazen_williams_c?;
                let v_mean = mean_specific_volume(ci, co, backend)?;
                let rho = 1.0 / v_mean;
                let q_vol = (m_in * v_mean).abs();
                let sign = if m_in >= 0.0 { 1.0 } else { -1.0 };
                let hf = 10.67 * l * q_vol.powf(1.852) / (c_hw.powf(1.852) * d.powf(4.8704));
                let dp = sign * rho * 9.80665 * hf;
                Some((p_in - p_out) - dp)
            }
            EquationKey::ThermalLoss => {
                let ka = self.ka?;
                let t_amb = self.t_amb?;
                let t_in = ci.temperature(backend)?;
                let t_out = co.temperature(backend)?;
                let t_mean = 0.5 * (t_in + t_out);
                Some(self.comp_var_value(CompVar::Heat) + ka * (t_mean - t_amb))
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
            EquationKey::Zeta | EquationKey::Darcy | EquationKey::HazenWilliams => {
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
            EquationKey::ThermalLoss => {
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

    #[test]
    fn pipe_energy_balance_and_darcy_zeta() {
        let mut pipe = Pipe::new(CompId(0), "pipe");
        pipe.set_q(-1000.0);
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
        outg.base_mut().p = 2.9e5;
        outg.base_mut().h = 399e3;
        outg.base_mut().fluid = crate::data::FluidComposition::from_map(&[("water".to_string(), 1.0)]);
        pipe.base.inl.push(ConnId(0));
        pipe.base.outl.push(ConnId(1));

        let b = MockFluidBackend::new();
        let conns = vec![inc, outg];
        assert_eq!(pipe.eval_residual(&EquationKey::EnergyBalance, &conns, &b), Some(0.0));

        let zeta = pipe.calc_zeta(&conns, &b).unwrap();
        pipe.set_zeta(zeta);
        assert!(pipe.eval_residual(&EquationKey::Zeta, &conns, &b).unwrap().abs() < 1e-6);

        pipe.set_darcy(100.0, 0.1, 1e-4);
        assert!(pipe.eval_residual(&EquationKey::Darcy, &conns, &b).unwrap().is_finite());
    }
}
