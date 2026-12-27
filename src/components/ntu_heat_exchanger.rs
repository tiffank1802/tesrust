//! NTU / effectiveness heat exchanger.
//!
//! Mirrors `tespy.components.heat_exchangers.ntu.NTUHeatExchanger`. Uses the
//! effectiveness–NTU method: given `UA` (or `NTU` or `eps`), the heat flow is
//! `Q = ε·C_min·(T_in1 - T_in2)` where `ε = f(NTU, C_r)` depends on the flow
//! arrangement.

use super::base::{Component, ComponentBase, CompId, CompVar, EquationKey};
use super::heat_exchanger::HeatExchanger;
use crate::connections::Connection;
use crate::data::SimpleDataContainer;
use crate::fluid::FluidBackend;
use crate::units::Quantity;

/// Effectiveness for a counter-flow arrangement.
fn eps_counterflow(ntu: f64, cr: f64) -> f64 {
    if (cr - 1.0).abs() < 1e-12 {
        return ntu / (1.0 + ntu);
    }
    let exp = (-ntu * (1.0 - cr)).exp();
    (1.0 - exp) / (1.0 - cr * exp)
}

/// Effectiveness for a parallel-flow arrangement.
fn eps_parallel(ntu: f64, cr: f64) -> f64 {
    (1.0 - (-ntu * (1.0 + cr)).exp()) / (1.0 + cr)
}

/// Effectiveness for a shell-and-tube arrangement with `n` shell passes.
fn eps_shell(ntu: f64, cr: f64, n: i32) -> f64 {
    // Standard shell-and-tube (n shell passes, each counterflow).
    let mut eps = 1.0 - 1.0 / (1.0 + ntu * (1.0 - cr.powi(n)) / (1.0 - cr.powi(n + 1)).max(1e-300));
    if n == 1 {
        eps = eps_counterflow(ntu, cr);
    }
    eps
}

/// The NTU / effectiveness heat exchanger.
#[derive(Debug, Clone)]
pub struct NTUHeatExchanger {
    pub base: HeatExchanger,
    /// Number of transfer units.
    pub ntu: f64,
    /// Effectiveness.
    pub eps: f64,
    /// Heat-capacity ratio `C_min/C_max`.
    pub cr: f64,
    /// Flow arrangement: `"counterflow"`, `"parallel"` or `"shell"`.
    pub arrangement: String,
    /// Number of shell passes (for shell-and-tube).
    pub num_shell_passes: i32,
}

impl NTUHeatExchanger {
    /// Create an NTU heat exchanger.
    pub fn new(id: CompId, label: &str) -> Self {
        let mut base = HeatExchanger::new(id, label);
        base.base.params.set("NTU", SimpleDataContainer::with_value(f64::NAN, f64::NAN, None));
        base.base.params.set("eps", SimpleDataContainer::with_value(f64::NAN, f64::NAN, None));
        base.base.params.set("C_r", SimpleDataContainer::with_value(f64::NAN, f64::NAN, None));
        NTUHeatExchanger {
            base,
            ntu: f64::NAN,
            eps: f64::NAN,
            cr: f64::NAN,
            arrangement: "counterflow".into(),
            num_shell_passes: 1,
        }
    }

    /// Set NTU.
    pub fn set_ntu(&mut self, ntu: f64) {
        self.ntu = ntu;
        self.base.base.params.set("NTU", SimpleDataContainer::with_value(ntu, ntu, None));
    }
    /// Set effectiveness.
    pub fn set_eps(&mut self, eps: f64) {
        self.eps = eps;
        self.base.base.params.set("eps", SimpleDataContainer::with_value(eps, eps, None));
    }
    /// Set the flow arrangement.
    pub fn set_arrangement(&mut self, arr: &str) {
        self.arrangement = arr.to_string();
    }
    /// Set the number of shell passes.
    pub fn set_num_shell_passes(&mut self, n: i32) {
        self.num_shell_passes = n;
    }

    /// Heat-capacity rates `(C1, C2)` = `m·cp` for both sides.
    fn heat_capacity_rates(
        conns: &[Connection],
        i1: usize,
        i2: usize,
        backend: &dyn FluidBackend,
    ) -> Option<(f64, f64)> {
        let c1 = &conns[i1];
        let c2 = &conns[i2];
        let f1 = c1.base().fluid.fluids.first()?;
        let f2 = c2.base().fluid.fluids.first()?;
        let t1 = c1.temperature(backend)?;
        let t2 = c2.temperature(backend)?;
        let cp1 = backend.cp_pt(f1, c1.base().p, t1).ok()?;
        let cp2 = backend.cp_pt(f2, c2.base().p, t2).ok()?;
        Some((c1.base().m * cp1, c2.base().m * cp2))
    }
}

impl Component for NTUHeatExchanger {
    fn base(&self) -> &ComponentBase {
        &self.base.base
    }
    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base.base
    }
    fn kind(&self) -> &str {
        "NTUHeatExchanger"
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
    fn as_any_mut(&mut self) -> &mut dyn std::any::Any {
        self
    }

    fn equation_keys(&self) -> Vec<EquationKey> {
        let mut keys = vec![EquationKey::EnergyBalanceConstraints];
        if !self.ntu.is_nan() {
            keys.push(EquationKey::NTU);
        }
        if !self.eps.is_nan() {
            keys.push(EquationKey::Eps);
        }
        if !self.base.ua.is_nan() {
            keys.push(EquationKey::UA);
        }
        keys
    }

    fn eval_residual(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        backend: &dyn FluidBackend,
    ) -> Option<f64> {
        let i1 = self.base.base.inl.first()?;
        let i2 = self.base.base.inl.get(1)?;
        let (i1, i2) = (i1.0, i2.0);

        match key {
            EquationKey::NTU => {
                // NTU specified: UA = NTU·C_min; residual uses eps from NTU.
                let (c1, c2) = Self::heat_capacity_rates(conns, i1, i2, backend)?;
                let c_min = c1.min(c2);
                let t_i1 = conns[i1].temperature(backend)?;
                let t_i2 = conns[i2].temperature(backend)?;
                let ntu = self.ntu;
                let cr = if c_min > 0.0 { (c_min / c1.max(c2)).max(0.0) } else { 0.0 };
                let eps = match self.arrangement.as_str() {
                    "parallel" => eps_parallel(ntu, cr),
                    "shell" => eps_shell(ntu, cr, self.num_shell_passes),
                    _ => eps_counterflow(ntu, cr),
                };
                let q = conns[i1].base().m * (conns[self.base.base.outl.first()?.0].base().h - conns[i1].base().h);
                Some(q + eps * c_min * (t_i1 - t_i2))
            }
            EquationKey::Eps => {
                // Effectiveness specified: residual = eps·C_min·(T_in1-T_in2) - Q.
                let (c1, c2) = Self::heat_capacity_rates(conns, i1, i2, backend)?;
                let c_min = c1.min(c2);
                let t_i1 = conns[i1].temperature(backend)?;
                let t_i2 = conns[i2].temperature(backend)?;
                let o1 = self.base.base.outl.first()?;
                let q = conns[i1].base().m * (conns[o1.0].base().h - conns[i1].base().h);
                Some(q - self.eps * c_min * (t_i1 - t_i2))
            }
            EquationKey::UA => {
                // UA specified: NTU = UA/C_min, residual uses eps from NTU.
                let (c1, c2) = Self::heat_capacity_rates(conns, i1, i2, backend)?;
                let c_min = c1.min(c2);
                let t_i1 = conns[i1].temperature(backend)?;
                let t_i2 = conns[i2].temperature(backend)?;
                let ntu = if c_min > 0.0 { self.base.ua / c_min } else { 0.0 };
                let cr = if c_min > 0.0 { (c_min / c1.max(c2)).max(0.0) } else { 0.0 };
                let eps = match self.arrangement.as_str() {
                    "parallel" => eps_parallel(ntu, cr),
                    "shell" => eps_shell(ntu, cr, self.num_shell_passes),
                    _ => eps_counterflow(ntu, cr),
                };
                let o1 = self.base.base.outl.first()?;
                let q = conns[i1].base().m * (conns[o1.0].base().h - conns[i1].base().h);
                Some(q + eps * c_min * (t_i1 - t_i2))
            }
            _ => self.base.eval_residual(key, conns, backend),
        }
    }

    fn dependents(&self, key: &EquationKey) -> Vec<(crate::connections::ConnId, Quantity)> {
        let i1 = self.base.base.inl.first().copied();
        let i2 = self.base.base.inl.get(1).copied();
        let o1 = self.base.base.outl.first().copied();
        let mut v = Vec::new();
        if let Some(c) = i1 {
            v.push((c, Quantity::MassFlow));
            v.push((c, Quantity::Pressure));
            v.push((c, Quantity::Enthalpy));
        }
        if let Some(c) = i2 {
            v.push((c, Quantity::MassFlow));
            v.push((c, Quantity::Pressure));
            v.push((c, Quantity::Enthalpy));
        }
        if let Some(c) = o1 {
            v.push((c, Quantity::Pressure));
            v.push((c, Quantity::Enthalpy));
        }
        let _ = key;
        v
    }

    fn comp_vars(&self) -> Vec<CompVar> {
        self.base.comp_vars()
    }
}

// Silence the unused helper (kept for API symmetry).
#[allow(dead_code)]
fn _arrangement_helper(hx: &NTUHeatExchanger) -> &str {
    &hx.arrangement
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
    fn counterflow_effectiveness_cr_one() {
        // eps = NTU/(1+NTU) for C_r = 1.
        assert!((eps_counterflow(2.0, 1.0) - 2.0 / 3.0).abs() < 1e-9);
    }

    #[test]
    fn counterflow_effectiveness_cr_zero() {
        // eps = 1 - exp(-NTU) for C_r = 0.
        assert!((eps_counterflow(1.0, 0.0) - (1.0 - (-1.0_f64).exp())).abs() < 1e-9);
    }

    #[test]
    fn ntu_residual_evaluates() {
        let mut hx = NTUHeatExchanger::new(CompId(0), "ntu");
        hx.set_ntu(2.0);
        hx.base.base.inl.push(ConnId(0));
        hx.base.base.inl.push(ConnId(1));
        hx.base.base.outl.push(ConnId(2));
        hx.base.base.outl.push(ConnId(3));
        let conns = vec![conn(0, 1.0, 1e5, 84006.0), conn(1, 1.0, 1e5, 400e3), conn(2, 1.0, 1e5, 83000.0), conn(3, 1.0, 1e5, 401e3)];
        let b = MockFluidBackend::new();
        let r = hx.eval_residual(&EquationKey::NTU, &conns, &b);
        assert!(r.is_some());
    }
}
