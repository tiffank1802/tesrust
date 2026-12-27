//! Reaction-based components: fuel cell and water electrolyzer.
//!
//! Mirrors `tespy.components.reactors`. Both components balance the reaction
//! energy (production/consumption of `H2O`, `H2`, `O2`) against a power
//! connector, using the minimum specific energy `e0` for the water reaction:
//!
//! ```text
//! e0 = -(2*hf[H2O] - 2*hf[H2] - hf[O2]) / (2*M[H2])
//! ```
//! with `hf[H2O] = -286000` J/mol.

use super::base::{Component, ComponentBase, CompId, CompVar, EquationKey};
use crate::connections::{ConnId, Connection};
use crate::data::SimpleDataContainer;
use crate::fluid::FluidBackend;
use crate::units::Quantity;

/// Reference temperature (25 °C) and pressure (1 bar) for the reference states.
const T_REF: f64 = 298.15;
const P_REF: f64 = 1e5;

/// Reference enthalpy of a single-fluid connection at (T_REF, P_REF).
fn ref_enthalpy(c: &Connection, backend: &dyn FluidBackend) -> f64 {
    let fluid = c.base().fluid.fluids.first().map(|s| s.as_str()).unwrap_or("");
    backend
        .h_pt(fluid, P_REF, T_REF)
        .or_else(|_| backend.h_pt(fluid, P_REF, 298.15))
        .unwrap_or(0.0)
}

/// The minimum specific energy for the water reaction (J/kg H2).
///
/// Positive for electrolysis (energy required), negative for the fuel cell
/// (energy released).
fn calc_e0(backend: &dyn FluidBackend, h2_fluid: &str) -> f64 {
    let m_h2 = backend.molar_mass(h2_fluid) / 1000.0;
    let hf_h2o = -286000.0;
    let hf_h2 = 0.0;
    let hf_o2 = 0.0;
    -(2.0 * hf_h2o - 2.0 * hf_h2 - hf_o2) / (2.0 * m_h2)
}

/// A fuel cell: produces electric power from the H2/O2 reaction, with a
/// cooling-water loop.
///
/// Ports: `in1`/`out1` cooling water, `in2` O2, `in3` H2, `out2` water
/// vapour, and a power outlet.
#[derive(Debug, Clone)]
pub struct FuelCell {
    pub base: ComponentBase,
    /// Power output (result / set parameter), W.
    pub p: f64,
    /// Lower specific energy `e0` (J/kg H2).
    pub e0: f64,
    /// Efficiency.
    pub eta: f64,
    /// Heat output, W.
    pub q: f64,
    /// Specific energy (J/kg H2).
    pub e: f64,
}

impl FuelCell {
    /// Create a fuel cell.
    pub fn new(id: CompId, label: &str) -> Self {
        let mut base = ComponentBase::new(id, label);
        for name in ["P", "eta", "Q", "e"] {
            base.params.set(name, SimpleDataContainer::with_value(f64::NAN, f64::NAN, None));
        }
        FuelCell { base, p: f64::NAN, e0: 0.0, eta: f64::NAN, q: f64::NAN, e: f64::NAN }
    }
    /// Set the power output (W).
    pub fn set_p(&mut self, p: f64) {
        self.p = p;
        self.base.power = Some(p);
        self.base.params.set("P", SimpleDataContainer::with_value(p, p, None));
    }
    /// Set the cooling heat output (W).
    pub fn set_q(&mut self, q: f64) {
        self.q = q;
        self.base.heat = Some(q);
        self.base.params.set("Q", SimpleDataContainer::with_value(q, q, None));
    }
    /// Set the efficiency.
    pub fn set_eta(&mut self, eta: f64) {
        self.eta = eta;
        self.base.params.set("eta", SimpleDataContainer::with_value(eta, eta, None));
    }

    /// The computed power `calc_P` (mirrors TESPy, negative for power output).
    fn calc_p(
        conns: &[Connection],
        inl: &[ConnId],
        outl: &[ConnId],
        e0: f64,
        backend: &dyn FluidBackend,
    ) -> f64 {
        let in1 = &conns[inl[0].0];
        let in2 = &conns[inl[1].0];
        let in3 = &conns[inl[2].0];
        let out1 = &conns[outl[0].0];
        let out2 = &conns[outl[1].0];
        let h_refh2o = ref_enthalpy(out2, backend);
        let h_refo2 = ref_enthalpy(in2, backend);
        let h_refh2 = ref_enthalpy(in3, backend);
        -in3.base().m * (in3.base().h - h_refh2 + e0)
            - in2.base().m * (in2.base().h - h_refo2)
            + in1.base().m * (out1.base().h - in1.base().h)
            + out2.base().m * (out2.base().h - h_refh2o)
    }
}

impl Component for FuelCell {
    fn base(&self) -> &ComponentBase {
        &self.base
    }
    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base
    }
    fn kind(&self) -> &str {
        "FuelCell"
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
            EquationKey::ReactorMassFlow,
            EquationKey::EnergyBalance,
            EquationKey::Heat,
            EquationKey::PressureEquality,
        ];
        if !self.base.power_outl.is_empty() {
            keys.push(EquationKey::EnergyConnectorBalance);
        }
        if !self.eta.is_nan() {
            keys.push(EquationKey::EtaFunc);
        }
        if !self.e.is_nan() {
            keys.push(EquationKey::SpecificEnergy);
        }
        keys
    }
    fn eval_residual(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        backend: &dyn FluidBackend,
    ) -> Option<f64> {
        let inl: Vec<ConnId> = self.base.inl.clone();
        let outl: Vec<ConnId> = self.base.outl.clone();
        if inl.len() < 3 || outl.len() < 2 {
            return None;
        }
        let p_val = self.base.power.unwrap_or(self.p);
        let q_val = self.base.heat.unwrap_or(self.q);
        match key {
            EquationKey::MassFlowEquality => Some(conns[inl[0].0].base().m - conns[outl[0].0].base().m),
            EquationKey::PressureEquality => Some(conns[inl[0].0].base().p - conns[outl[0].0].base().p),
            EquationKey::ReactorMassFlow => {
                // Two scalarized equations (O2 in = x_o2*m_out2; H2 in = (1-x_o2)*m_out2).
                let m_o2 = backend.molar_mass("O2") / 1000.0;
                let m_h2 = backend.molar_mass("H2") / 1000.0;
                let x_o2 = m_o2 / (m_o2 + 2.0 * m_h2);
                let out_h2o = conns[outl[1].0].base().m;
                let r1 = x_o2 * out_h2o - conns[inl[1].0].base().m;
                let r2 = (1.0 - x_o2) * out_h2o - conns[inl[2].0].base().m;
                Some(r1.abs().max(r2.abs()))
            }
            EquationKey::EnergyBalance => {
                let e0 = calc_e0(backend, "H2");
                let cp = Self::calc_p(conns, &inl, &outl, e0, backend);
                Some(p_val - cp)
            }
            EquationKey::EtaFunc => {
                let e0 = calc_e0(backend, "H2");
                let m_h2 = conns[inl[2].0].base().m;
                Some(p_val + self.eta * m_h2 * e0)
            }
            EquationKey::Heat => {
                // Q = m_in1 (h_in1 - h_out1) (heat rejected to cooling water, negative)
                let i = &conns[inl[0].0];
                let o = &conns[outl[0].0];
                Some(q_val - i.base().m * (i.base().h - o.base().h))
            }
            EquationKey::SpecificEnergy => {
                let m_h2 = conns[inl[2].0].base().m;
                Some(p_val - m_h2 * self.e)
            }
            EquationKey::EnergyConnectorBalance => {
                if let Some(pid) = self.base.power_outl.first() {
                    Some(conns.get(pid.0).map(|c| c.base().m * 0.0).unwrap_or(0.0) - p_val)
                } else {
                    Some(-p_val)
                }
            }
            _ => None,
        }
    }
    fn eval_residuals(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        backend: &dyn FluidBackend,
    ) -> Vec<f64> {
        if *key == EquationKey::ReactorMassFlow {
            if self.base.inl.len() < 3 || self.base.outl.len() < 2 {
                return Vec::new();
            }
            let m_o2 = backend.molar_mass("O2") / 1000.0;
            let m_h2 = backend.molar_mass("H2") / 1000.0;
            let x_o2 = m_o2 / (m_o2 + 2.0 * m_h2);
            let out_h2o = conns[self.base.outl[1].0].base().m;
            return vec![
                x_o2 * out_h2o - conns[self.base.inl[1].0].base().m,
                (1.0 - x_o2) * out_h2o - conns[self.base.inl[2].0].base().m,
            ];
        }
        self.eval_residual(key, conns, backend).into_iter().collect()
    }
    fn dependents(&self, key: &EquationKey) -> Vec<(ConnId, Quantity)> {
        let mut v = Vec::new();
        for id in self.base.inl.iter().chain(self.base.outl.iter()) {
            match key {
                EquationKey::MassFlowEquality | EquationKey::ReactorMassFlow => {
                    v.push((*id, Quantity::MassFlow));
                }
                EquationKey::PressureEquality => {
                    v.push((*id, Quantity::Pressure));
                }
                EquationKey::EnergyBalance | EquationKey::EtaFunc | EquationKey::Heat | EquationKey::SpecificEnergy => {
                    v.push((*id, Quantity::MassFlow));
                    v.push((*id, Quantity::Enthalpy));
                }
                _ => {}
            }
        }
        v
    }
    fn comp_vars(&self) -> Vec<CompVar> {
        vec![CompVar::Power, CompVar::Heat]
    }
    fn comp_var_value(&self, var: CompVar) -> f64 {
        match var {
            CompVar::Power => self.base.power.unwrap_or(self.p),
            CompVar::Heat => self.base.heat.unwrap_or(self.q),
        }
    }
    fn set_comp_var(&mut self, var: CompVar, value: f64) {
        match var {
            CompVar::Power => {
                self.p = value;
                self.base.power = Some(value);
            }
            CompVar::Heat => {
                self.q = value;
                self.base.heat = Some(value);
            }
        }
    }
}

/// A water electrolyzer: splits water into H2 and O2 using electric power.
///
/// Ports: `in1`/`out1` cooling water, `in2` feed water, `out1` cooling water
/// outlet, `out2` O2, `out3` H2, and a power inlet.
#[derive(Debug, Clone)]
pub struct WaterElectrolyzer {
    pub base: ComponentBase,
    /// Power input (set parameter / result), W.
    pub p: f64,
    /// Minimum specific energy `e0` (J/kg H2).
    pub e0: f64,
    /// Electrolysis efficiency.
    pub eta: f64,
    /// Heat output, W.
    pub q: f64,
    /// Specific energy (J/kg H2).
    pub e: f64,
}

impl WaterElectrolyzer {
    /// Create a water electrolyzer.
    pub fn new(id: CompId, label: &str) -> Self {
        let mut base = ComponentBase::new(id, label);
        for name in ["P", "eta", "Q", "e"] {
            base.params.set(name, SimpleDataContainer::with_value(f64::NAN, f64::NAN, None));
        }
        WaterElectrolyzer { base, p: f64::NAN, e0: 0.0, eta: f64::NAN, q: f64::NAN, e: f64::NAN }
    }
    /// Set the power input (W).
    pub fn set_p(&mut self, p: f64) {
        self.p = p;
        self.base.power = Some(p);
        self.base.params.set("P", SimpleDataContainer::with_value(p, p, None));
    }
    /// Set the cooling heat output (W).
    pub fn set_q(&mut self, q: f64) {
        self.q = q;
        self.base.heat = Some(q);
        self.base.params.set("Q", SimpleDataContainer::with_value(q, q, None));
    }
    /// Set the efficiency.
    pub fn set_eta(&mut self, eta: f64) {
        self.eta = eta;
        self.base.params.set("eta", SimpleDataContainer::with_value(eta, eta, None));
    }

    fn calc_p(
        conns: &[Connection],
        inl: &[ConnId],
        outl: &[ConnId],
        e0: f64,
        backend: &dyn FluidBackend,
    ) -> f64 {
        let in1 = &conns[inl[0].0];
        let in2 = &conns[inl[1].0];
        let out1 = &conns[outl[0].0];
        let out2 = &conns[outl[1].0];
        let out3 = &conns[outl[2].0];
        let h_refh2o = ref_enthalpy(in2, backend);
        let h_refo2 = ref_enthalpy(out2, backend);
        let h_refh2 = ref_enthalpy(out3, backend);
        -in2.base().m * (in2.base().h - h_refh2o)
            + in1.base().m * (out1.base().h - in1.base().h)
            + out2.base().m * (out2.base().h - h_refo2)
            + out3.base().m * (out3.base().h - h_refh2 + e0)
    }
}

impl Component for WaterElectrolyzer {
    fn base(&self) -> &ComponentBase {
        &self.base
    }
    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base
    }
    fn kind(&self) -> &str {
        "WaterElectrolyzer"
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
            EquationKey::ReactorMassFlow,
            EquationKey::EnergyBalance,
            EquationKey::Heat,
            EquationKey::PressureEquality,
        ];
        if !self.base.power_inl.is_empty() {
            keys.push(EquationKey::EnergyConnectorBalance);
        }
        if !self.eta.is_nan() {
            keys.push(EquationKey::EtaFunc);
        }
        if !self.e.is_nan() {
            keys.push(EquationKey::SpecificEnergy);
        }
        keys
    }
    fn eval_residual(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        backend: &dyn FluidBackend,
    ) -> Option<f64> {
        let inl: Vec<ConnId> = self.base.inl.clone();
        let outl: Vec<ConnId> = self.base.outl.clone();
        if inl.len() < 2 || outl.len() < 3 {
            return None;
        }
        let p_val = self.base.power.unwrap_or(self.p);
        let q_val = self.base.heat.unwrap_or(self.q);
        match key {
            EquationKey::MassFlowEquality => Some(conns[inl[0].0].base().m - conns[outl[0].0].base().m),
            EquationKey::PressureEquality => Some(conns[inl[0].0].base().p - conns[outl[0].0].base().p),
            EquationKey::ReactorMassFlow => {
                let m_o2 = backend.molar_mass("O2") / 1000.0;
                let m_h2 = backend.molar_mass("H2") / 1000.0;
                let x_o2 = m_o2 / (m_o2 + 2.0 * m_h2);
                let in_h2o = conns[inl[1].0].base().m;
                let r1 = x_o2 * in_h2o - conns[outl[1].0].base().m;
                let r2 = (1.0 - x_o2) * in_h2o - conns[outl[2].0].base().m;
                Some(r1.abs().max(r2.abs()))
            }
            EquationKey::EnergyBalance => {
                let e0 = calc_e0(backend, "H2");
                let cp = Self::calc_p(conns, &inl, &outl, e0, backend);
                Some(p_val - cp)
            }
            EquationKey::GasTemperature => {
                let o2 = &conns[outl[1].0];
                let h2 = &conns[outl[2].0];
                let t_o2 = if o2.base().t_spec.is_nan() { T_REF } else { o2.base().t_spec };
                let t_h2 = if h2.base().t_spec.is_nan() { T_REF } else { h2.base().t_spec };
                Some(t_o2 - t_h2)
            }
            EquationKey::EtaFunc => {
                let e0 = calc_e0(backend, "H2");
                let m_h2 = conns[outl[2].0].base().m;
                Some(p_val * self.eta - m_h2 * e0)
            }
            EquationKey::Heat => {
                let i = &conns[inl[0].0];
                let o = &conns[outl[0].0];
                Some(q_val - i.base().m * (i.base().h - o.base().h))
            }
            EquationKey::SpecificEnergy => {
                let m_h2 = conns[outl[2].0].base().m;
                Some(p_val - m_h2 * self.e)
            }
            EquationKey::EnergyConnectorBalance => {
                if let Some(pid) = self.base.power_inl.first() {
                    Some(conns.get(pid.0).map(|c| c.base().m * 0.0).unwrap_or(0.0) - p_val)
                } else {
                    Some(-p_val)
                }
            }
            _ => None,
        }
    }
    fn eval_residuals(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        backend: &dyn FluidBackend,
    ) -> Vec<f64> {
        if *key == EquationKey::ReactorMassFlow {
            if self.base.inl.len() < 2 || self.base.outl.len() < 3 {
                return Vec::new();
            }
            let m_o2 = backend.molar_mass("O2") / 1000.0;
            let m_h2 = backend.molar_mass("H2") / 1000.0;
            let x_o2 = m_o2 / (m_o2 + 2.0 * m_h2);
            let in_h2o = conns[self.base.inl[1].0].base().m;
            return vec![
                x_o2 * in_h2o - conns[self.base.outl[1].0].base().m,
                (1.0 - x_o2) * in_h2o - conns[self.base.outl[2].0].base().m,
            ];
        }
        self.eval_residual(key, conns, backend).into_iter().collect()
    }
    fn dependents(&self, key: &EquationKey) -> Vec<(ConnId, Quantity)> {
        let mut v = Vec::new();
        for id in self.base.inl.iter().chain(self.base.outl.iter()) {
            match key {
                EquationKey::MassFlowEquality | EquationKey::ReactorMassFlow => {
                    v.push((*id, Quantity::MassFlow));
                }
                EquationKey::PressureEquality => {
                    v.push((*id, Quantity::Pressure));
                }
                EquationKey::EnergyBalance | EquationKey::EtaFunc | EquationKey::Heat | EquationKey::SpecificEnergy => {
                    v.push((*id, Quantity::MassFlow));
                    v.push((*id, Quantity::Enthalpy));
                }
                _ => {}
            }
        }
        v
    }
    fn comp_vars(&self) -> Vec<CompVar> {
        vec![CompVar::Power, CompVar::Heat]
    }
    fn comp_var_value(&self, var: CompVar) -> f64 {
        match var {
            CompVar::Power => self.base.power.unwrap_or(self.p),
            CompVar::Heat => self.base.heat.unwrap_or(self.q),
        }
    }
    fn set_comp_var(&mut self, var: CompVar, value: f64) {
        match var {
            CompVar::Power => {
                self.p = value;
                self.base.power = Some(value);
            }
            CompVar::Heat => {
                self.q = value;
                self.base.heat = Some(value);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::connections::{Connection, ConnectionBase};
    use crate::fluid::MockFluidBackend;

    fn conn(id: usize, m: f64, p: f64, h: f64, t: Option<f64>, fluid: &str) -> Connection {
        let mut c = Connection::new(ConnectionBase::new(
            ConnId(id), "c", (CompId(0), "out".into()), (CompId(1), "in".into()),
        ));
        c.base_mut().m = m;
        c.base_mut().p = p;
        c.base_mut().h = h;
        c.base_mut().t_spec = t.unwrap_or(f64::NAN);
        c.base_mut().fluid = crate::data::FluidComposition::from_map(
            &[(fluid.to_string(), 1.0)],
        );
        c
    }

    #[test]
    fn fuel_cell_calc_p_evaluates() {
        let mut fc = FuelCell::new(CompId(0), "fc");
        fc.base.inl = vec![ConnId(0), ConnId(1), ConnId(2)];
        fc.base.outl = vec![ConnId(3), ConnId(4)];
        let b = MockFluidBackend::new();
        let conns = vec![
            conn(0, 1.0, 1e5, 250e3, None, "H2O"),
            conn(1, 0.5, 1e5, 250e3, None, "O2"),
            conn(2, 0.1, 1e5, 300e3, None, "H2"),
            conn(3, 1.0, 1e5, 260e3, None, "H2O"),
            conn(4, 0.6, 1e5, 250e3, None, "H2O"),
        ];
        let e0 = calc_e0(&b, "H2");
        let cp = FuelCell::calc_p(&conns, &fc.base.inl, &fc.base.outl, e0, &b);
        assert!(cp.is_finite());
    }

    #[test]
    fn water_electrolyzer_eta_residual() {
        let mut we = WaterElectrolyzer::new(CompId(0), "we");
        we.set_p(1e6);
        we.set_eta(0.8);
        we.base.inl = vec![ConnId(0), ConnId(1)];
        we.base.outl = vec![ConnId(2), ConnId(3), ConnId(4)];
        let b = MockFluidBackend::new();
        let conns = vec![
            conn(0, 1.0, 1e5, 250e3, None, "H2O"),
            conn(1, 1.0, 1e5, 250e3, None, "H2O"),
            conn(2, 1.0, 1e5, 260e3, None, "H2O"),
            conn(3, 0.5, 1e5, 300e3, None, "O2"),
            conn(4, 0.1, 1e5, 300e3, None, "H2"),
        ];
        let r = we.eval_residual(&EquationKey::EtaFunc, &conns, &b).unwrap();
        assert!(r.is_finite());
    }
}
