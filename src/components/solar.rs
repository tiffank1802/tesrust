//! Solar collectors.
//!
//! Mirrors `tespy.components.heat_exchangers.solar_collector` and
//! `...parabolic_trough`. The solar collector is a single-pass heat exchanger
//! whose energy balance is driven by solar irradiance rather than a prescribed
//! heat flow:
//!
//! ```text
//! 0 = m·(h_out - h_in) - A·[E·eta_opt - a1·(Tm - Tamb) - a2·(Tm - Tamb)^2]
//! ```
//!
//! with `Tm = (T_in + T_out)/2`. The parabolic trough adds an incidence-angle
//! modifier and a direct-optical-concentration term.

use super::base::{Component, ComponentBase, CompId, CompVar, EquationKey};
use super::simple_heat_exchanger::SimpleHeatExchanger;
use crate::connections::Connection;
use crate::data::SimpleDataContainer;
use crate::fluid::FluidBackend;
use crate::units::Quantity;

/// Shared solar-collector parameters.
#[derive(Debug, Clone)]
pub struct SolarParams {
    /// Collector area, m².
    pub a: f64,
    /// Solar irradiance, W/m².
    pub e: f64,
    /// Optical efficiency.
    pub eta_opt: f64,
    /// Ambient temperature, K.
    pub tamb: f64,
    /// Linear heat-loss coefficient, W/(m²·K).
    pub lkf_lin: f64,
    /// Quadratic heat-loss coefficient, W/(m²·K²).
    pub lkf_quad: f64,
}

impl SolarParams {
    fn set_all(base: &mut ComponentBase, p: &SolarParams) {
        base.params.set("A", SimpleDataContainer::with_value(p.a, p.a, None));
        base.params.set("E", SimpleDataContainer::with_value(p.e, p.e, None));
        base.params.set("eta_opt", SimpleDataContainer::with_value(p.eta_opt, p.eta_opt, None));
        base.params.set("Tamb", SimpleDataContainer::with_value(p.tamb, p.tamb, None));
        base.params.set("lkf_lin", SimpleDataContainer::with_value(p.lkf_lin, p.lkf_lin, None));
        base.params.set("lkf_quad", SimpleDataContainer::with_value(p.lkf_quad, p.lkf_quad, None));
    }
}

/// A flat-plate solar collector.
#[derive(Debug, Clone)]
pub struct SolarCollector {
    pub base: SimpleHeatExchanger,
    pub solar: SolarParams,
    /// Heat loss, W (computed).
    pub q_loss: f64,
}

impl SolarCollector {
    /// Create a solar collector with the given solar parameters.
    pub fn new(id: CompId, label: &str, solar: SolarParams) -> Self {
        let mut base = SimpleHeatExchanger::new(id, label);
        SolarParams::set_all(&mut base.base, &solar);
        SolarCollector { base, solar, q_loss: f64::NAN }
    }

    fn energy_group_residual(
        solar: &SolarParams,
        conns: &[Connection],
        i: usize,
        o: usize,
        _backend: &dyn FluidBackend,
    ) -> Option<f64> {
        let t_in = conns[i].temperature(_backend)?;
        let t_out = conns[o].temperature(_backend)?;
        let t_m = 0.5 * (t_in + t_out);
        let q = conns[i].base().m * (conns[o].base().h - conns[i].base().h);
        let loss = solar.lkf_lin * (t_m - solar.tamb) + solar.lkf_quad * (t_m - solar.tamb).powi(2);
        Some(q - solar.a * (solar.e * solar.eta_opt - loss))
    }
}

impl Component for SolarCollector {
    fn base(&self) -> &ComponentBase {
        &self.base.base
    }
    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base.base
    }
    fn kind(&self) -> &str {
        "SolarCollector"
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
            EquationKey::SolarEnergy,
        ];
        if self.base.pr.is_some() {
            keys.push(EquationKey::PressureRatio);
        }
        if !self.q_loss.is_nan() {
            keys.push(EquationKey::QLoss);
        }
        keys
    }
    fn eval_residual(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        backend: &dyn FluidBackend,
    ) -> Option<f64> {
        match key {
            EquationKey::SolarEnergy => {
                let i = self.base.base.inl.first()?;
                let o = self.base.base.outl.first()?;
                Self::energy_group_residual(&self.solar, conns, i.0, o.0, backend)
            }
            EquationKey::QLoss => {
                let i = self.base.base.inl.first()?;
                let q = conns[i.0].base().m * (conns[self.base.base.outl.first()?.0].base().h - conns[i.0].base().h);
                Some(self.q_loss + self.solar.a * self.solar.e - q)
            }
            _ => self.base.eval_residual(key, conns, backend),
        }
    }
    fn dependents(&self, key: &EquationKey) -> Vec<(crate::connections::ConnId, Quantity)> {
        match key {
            EquationKey::SolarEnergy => {
                let mut v = Vec::new();
                if let Some(i) = self.base.base.inl.first().copied() {
                    v.push((i, Quantity::MassFlow));
                    v.push((i, Quantity::Pressure));
                    v.push((i, Quantity::Enthalpy));
                }
                if let Some(o) = self.base.base.outl.first().copied() {
                    v.push((o, Quantity::Pressure));
                    v.push((o, Quantity::Enthalpy));
                }
                v
            }
            _ => self.base.dependents(key),
        }
    }
    fn comp_vars(&self) -> Vec<CompVar> {
        vec![CompVar::Heat]
    }
}

/// A parabolic-trough solar collector with incidence-angle and concentration
/// terms.
#[derive(Debug, Clone)]
pub struct ParabolicTrough {
    pub base: SimpleHeatExchanger,
    pub solar: SolarParams,
    /// Direct optical concentration.
    pub doc: f64,
    /// Incline angle, rad.
    pub aoi: f64,
    /// Incidence-angle modifier coefficient 1.
    pub iam_1: f64,
    /// Incidence-angle modifier coefficient 2.
    pub iam_2: f64,
    /// Linear heat-loss coefficient (trough).
    pub c_1: f64,
    /// Quadratic heat-loss coefficient (trough).
    pub c_2: f64,
    /// Heat loss, W (computed).
    pub q_loss: f64,
}

impl ParabolicTrough {
    /// Create a parabolic trough.
    pub fn new(id: CompId, label: &str, solar: SolarParams) -> Self {
        let mut base = SimpleHeatExchanger::new(id, label);
        SolarParams::set_all(&mut base.base, &solar);
        let c_1 = solar.lkf_lin;
        let c_2 = solar.lkf_quad;
        for (name, val) in [
            ("doc", 0.0),
            ("aoi", 0.0),
            ("iam_1", 0.0),
            ("iam_2", 0.0),
            ("c_1", c_1),
            ("c_2", c_2),
        ] {
            base.base.params.set(name, SimpleDataContainer::with_value(val, val, None));
        }
        ParabolicTrough {
            base,
            solar,
            doc: f64::NAN,
            aoi: 0.0,
            iam_1: 0.0,
            iam_2: 0.0,
            c_1,
            c_2,
            q_loss: f64::NAN,
        }
    }

    /// Set the direct optical concentration.
    pub fn set_doc(&mut self, doc: f64) {
        self.doc = doc;
        self.base.base.params.set("doc", SimpleDataContainer::with_value(doc, doc, None));
    }
    /// Set the incidence angle (rad).
    pub fn set_aoi(&mut self, aoi: f64) {
        self.aoi = aoi;
        self.base.base.params.set("aoi", SimpleDataContainer::with_value(aoi, aoi, None));
    }
    /// Set the incidence-angle modifier coefficients.
    pub fn set_iam(&mut self, iam_1: f64, iam_2: f64) {
        self.iam_1 = iam_1;
        self.iam_2 = iam_2;
        self.base.base.params.set("iam_1", SimpleDataContainer::with_value(iam_1, iam_1, None));
        self.base.base.params.set("iam_2", SimpleDataContainer::with_value(iam_2, iam_2, None));
    }
    /// Set the heat-loss coefficients.
    pub fn set_loss_coeffs(&mut self, c_1: f64, c_2: f64) {
        self.c_1 = c_1;
        self.c_2 = c_2;
        self.base.base.params.set("c_1", SimpleDataContainer::with_value(c_1, c_1, None));
        self.base.base.params.set("c_2", SimpleDataContainer::with_value(c_2, c_2, None));
    }

    fn energy_group_residual(
        self: &ParabolicTrough,
        conns: &[Connection],
        i: usize,
        o: usize,
        backend: &dyn FluidBackend,
    ) -> Option<f64> {
        let t_in = conns[i].temperature(backend)?;
        let t_out = conns[o].temperature(backend)?;
        let t_m = 0.5 * (t_in + t_out);
        let iam = 1.0 - self.iam_1 * self.aoi.abs() - self.iam_2 * self.aoi.powi(2);
        let q = conns[i].base().m * (conns[o].base().h - conns[i].base().h);
        let loss = self.c_1 * (t_m - self.solar.tamb) + self.c_2 * (t_m - self.solar.tamb).powi(2);
        let gain = self.solar.e * self.solar.eta_opt * self.doc.powf(1.5) * iam;
        Some(q - self.solar.a * (gain - loss))
    }
}

impl Component for ParabolicTrough {
    fn base(&self) -> &ComponentBase {
        &self.base.base
    }
    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base.base
    }
    fn kind(&self) -> &str {
        "ParabolicTrough"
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
            EquationKey::SolarEnergy,
        ];
        if self.base.pr.is_some() {
            keys.push(EquationKey::PressureRatio);
        }
        if !self.q_loss.is_nan() {
            keys.push(EquationKey::QLoss);
        }
        keys
    }
    fn eval_residual(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        backend: &dyn FluidBackend,
    ) -> Option<f64> {
        match key {
            EquationKey::SolarEnergy => {
                let i = self.base.base.inl.first()?;
                let o = self.base.base.outl.first()?;
                Self::energy_group_residual(self, conns, i.0, o.0, backend)
            }
            EquationKey::QLoss => {
                let i = self.base.base.inl.first()?;
                let q = conns[i.0].base().m * (conns[self.base.base.outl.first()?.0].base().h - conns[i.0].base().h);
                Some(self.q_loss + self.solar.a * self.solar.e - q)
            }
            _ => self.base.eval_residual(key, conns, backend),
        }
    }
    fn dependents(&self, key: &EquationKey) -> Vec<(crate::connections::ConnId, Quantity)> {
        match key {
            EquationKey::SolarEnergy => {
                let mut v = Vec::new();
                if let Some(i) = self.base.base.inl.first().copied() {
                    v.push((i, Quantity::MassFlow));
                    v.push((i, Quantity::Pressure));
                    v.push((i, Quantity::Enthalpy));
                }
                if let Some(o) = self.base.base.outl.first().copied() {
                    v.push((o, Quantity::Pressure));
                    v.push((o, Quantity::Enthalpy));
                }
                v
            }
            _ => self.base.dependents(key),
        }
    }
    fn comp_vars(&self) -> Vec<CompVar> {
        vec![CompVar::Heat]
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::components::CompId;
    use crate::connections::{ConnId, Connection, ConnectionBase};
    use crate::fluid::MockFluidBackend;

    fn conn(id: usize, m: f64, p: f64, h: f64) -> Connection {
        let mut c = Connection::new(ConnectionBase::new(
            ConnId(id), "c", (CompId(0), "out1".into()), (CompId(1), "in1".into()),
        ));
        c.base_mut().m = m;
        c.base_mut().p = p;
        c.base_mut().h = h;
        c.base_mut().fluid = crate::data::FluidComposition::from_map(&[("water".to_string(), 1.0)]);
        c
    }

    #[test]
    fn solar_collector_energy_residual() {
        let solar = SolarParams { a: 10.0, e: 800.0, eta_opt: 0.9, tamb: 300.0, lkf_lin: 1.0, lkf_quad: 0.0 };
        let sc = SolarCollector::new(CompId(0), "sc", solar);
        let mut sc = sc;
        sc.base.base.inl.push(ConnId(0));
        sc.base.base.outl.push(ConnId(1));
        let conns = vec![conn(0, 1.0, 1e5, 400e3), conn(1, 1.0, 1e5, 450e3)];
        let b = MockFluidBackend::new();
        let r = sc.eval_residual(&EquationKey::SolarEnergy, &conns, &b);
        assert!(r.is_some());
    }

    #[test]
    fn parabolic_trough_energy_residual() {
        let solar = SolarParams { a: 10.0, e: 800.0, eta_opt: 0.8, tamb: 300.0, lkf_lin: 1.0, lkf_quad: 0.0 };
        let mut pt = ParabolicTrough::new(CompId(0), "pt", solar);
        pt.set_doc(10.0);
        pt.set_aoi(0.0);
        pt.set_iam(0.0, 0.0);
        pt.base.base.inl.push(ConnId(0));
        pt.base.base.outl.push(ConnId(1));
        let conns = vec![conn(0, 1.0, 1e5, 400e3), conn(1, 1.0, 1e5, 500e3)];
        let b = MockFluidBackend::new();
        let r = pt.eval_residual(&EquationKey::SolarEnergy, &conns, &b);
        assert!(r.is_some());
    }
}
