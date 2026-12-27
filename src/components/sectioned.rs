//! Sectioned and moving-boundary heat exchangers.
//!
//! Mirrors `tespy.components.heat_exchangers.sectioned` and
//! `...movingboundary`. These split the heat exchanger into `num_sections`
//! axial sections, computing the logarithmic mean temperature difference per
//! section from discretized temperature profiles and summing. The per-section
//! LMTD uses [`smoothed_lmtd`] so the model stays continuous at pinches.

use super::base::{Component, ComponentBase, CompId, CompVar, EquationKey};
use super::heat_exchanger::{smoothed_lmtd, HeatExchanger};
use crate::connections::Connection;
use crate::data::SimpleDataContainer;
use crate::fluid::FluidBackend;
use crate::units::Quantity;

/// Compute the per-section logarithmic mean temperature differences from the
/// hot/cold temperature arrays at the section boundaries.
///
/// Reproduces `HeatExchanger._calc_lmtd_per_section` (with `postprocess=False`):
/// each adjacent pair of boundary temperatures yields a smoothed LMTD.
pub fn lmtd_per_section(t_hot: &[f64], t_cold: &[f64]) -> Option<Vec<f64>> {
    if t_hot.len() < 2 || t_cold.len() < 2 || t_hot.len() != t_cold.len() {
        return None;
    }
    let mut out = Vec::with_capacity(t_hot.len() - 1);
    for k in 0..(t_hot.len() - 1) {
        let td_a = t_hot[k] - t_cold[k];
        let td_b = t_hot[k + 1] - t_cold[k + 1];
        out.push(smoothed_lmtd(td_a, td_b));
    }
    Some(out)
}

/// Build linearly-interpolated temperature step arrays between the four
/// terminal temperatures, with `num_sections` interior steps.
///
/// `t_hot` runs from `T_in1` to `T_out1`; `t_cold` from `T_out2` to `T_in2`
/// (counter-flow arrangement).
fn interpolate_steps(
    t_hot_in: f64,
    t_hot_out: f64,
    t_cold_in: f64,
    t_cold_out: f64,
    num_sections: usize,
) -> (Vec<f64>, Vec<f64>) {
    let n = num_sections + 1;
    let mut hot = Vec::with_capacity(n);
    let mut cold = Vec::with_capacity(n);
    for k in 0..n {
        let f = k as f64 / num_sections as f64;
        hot.push(t_hot_in + (t_hot_out - t_hot_in) * f);
        // Counter-flow: cold runs opposite to hot.
        cold.push(t_cold_out + (t_cold_in - t_cold_out) * f);
    }
    (hot, cold)
}

/// The sectioned heat exchanger.
#[derive(Debug, Clone)]
pub struct SectionedHeatExchanger {
    pub base: HeatExchanger,
    /// Number of axial sections.
    pub num_sections: usize,
}

impl SectionedHeatExchanger {
    /// Create a sectioned heat exchanger.
    pub fn new(id: CompId, label: &str, num_sections: usize) -> Self {
        let mut base = HeatExchanger::new(id, label);
        base.base.params.set("num_sections", SimpleDataContainer::with_value(num_sections as f64, num_sections as f64, None));
        SectionedHeatExchanger { base, num_sections }
    }

    /// Set the heat flow `Q` (W).
    pub fn set_q(&mut self, q: f64) {
        self.base.set_q(q);
    }
    /// Set `UA` (W/K).
    pub fn set_ua(&mut self, ua: f64) {
        self.base.set_ua(ua);
    }
    /// Set `ttd_u` (K).
    pub fn set_ttd_u(&mut self, t: f64) {
        self.base.set_ttd_u(t);
    }
    /// Set `ttd_l` (K).
    pub fn set_ttd_l(&mut self, t: f64) {
        self.base.set_ttd_l(t);
    }
    /// Set `ttd_min` (K).
    pub fn set_ttd_min(&mut self, t: f64) {
        self.base.set_ttd_min(t);
    }
    /// Set the hot-side effectiveness.
    pub fn set_eff_hot(&mut self, e: f64) {
        self.base.set_eff_hot(e);
    }
    /// Set the cold-side effectiveness.
    pub fn set_eff_cold(&mut self, e: f64) {
        self.base.set_eff_cold(e);
    }
    /// Set the maximum effectiveness.
    pub fn set_eff_max(&mut self, e: f64) {
        self.base.set_eff_max(e);
    }

    /// The average sectioned LMTD from the current terminal temperatures.
    fn sectioned_lmtd(
        conns: &[Connection],
        i1: usize,
        i2: usize,
        o1: usize,
        o2: usize,
        num_sections: usize,
        backend: &dyn FluidBackend,
    ) -> Option<f64> {
        let t_i1 = conns[i1].temperature(backend)?;
        let t_i2 = conns[i2].temperature(backend)?;
        let t_o1 = conns[o1].temperature(backend)?;
        let t_o2 = conns[o2].temperature(backend)?;
        let (hot, cold) = interpolate_steps(t_i1, t_o1, t_i2, t_o2, num_sections.max(1));
        let sections = lmtd_per_section(&hot, &cold)?;
        if sections.is_empty() {
            return None;
        }
        Some(sections.iter().sum::<f64>() / sections.len() as f64)
    }
}

impl Component for SectionedHeatExchanger {
    fn base(&self) -> &ComponentBase {
        &self.base.base
    }
    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base.base
    }
    fn kind(&self) -> &str {
        "SectionedHeatExchanger"
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
    fn as_any_mut(&mut self) -> &mut dyn std::any::Any {
        self
    }
    fn equation_keys(&self) -> Vec<EquationKey> {
        self.base.equation_keys()
    }
    fn eval_residual(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        backend: &dyn FluidBackend,
    ) -> Option<f64> {
        if *key == EquationKey::UA {
            let i1 = self.base.base.inl.first()?;
            let i2 = self.base.base.inl.get(1)?;
            let o1 = self.base.base.outl.first()?;
            let o2 = self.base.base.outl.get(1)?;
            let q = conns[i1.0].base().m * (conns[o1.0].base().h - conns[i1.0].base().h);
            let lmtd = Self::sectioned_lmtd(conns, i1.0, i2.0, o1.0, o2.0, self.num_sections, backend)?;
            Some(q + self.base.ua * lmtd)
        } else {
            self.base.eval_residual(key, conns, backend)
        }
    }
    fn dependents(&self, key: &EquationKey) -> Vec<(crate::connections::ConnId, Quantity)> {
        self.base.dependents(key)
    }
    fn comp_vars(&self) -> Vec<CompVar> {
        self.base.comp_vars()
    }
}

/// A moving-boundary heat exchanger: a sectioned heat exchanger whose section
/// boundaries follow the phase-change (moving boundary) of the working fluid.
#[derive(Debug, Clone)]
pub struct MovingBoundaryHeatExchanger {
    pub base: SectionedHeatExchanger,
}

impl MovingBoundaryHeatExchanger {
    /// Create a moving-boundary heat exchanger.
    pub fn new(id: CompId, label: &str, num_sections: usize) -> Self {
        MovingBoundaryHeatExchanger { base: SectionedHeatExchanger::new(id, label, num_sections) }
    }
}

impl Component for MovingBoundaryHeatExchanger {
    fn base(&self) -> &ComponentBase {
        &self.base.base.base
    }
    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base.base.base
    }
    fn kind(&self) -> &str {
        "MovingBoundaryHeatExchanger"
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
    fn as_any_mut(&mut self) -> &mut dyn std::any::Any {
        self
    }
    fn equation_keys(&self) -> Vec<EquationKey> {
        self.base.equation_keys()
    }
    fn eval_residual(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        backend: &dyn FluidBackend,
    ) -> Option<f64> {
        self.base.eval_residual(key, conns, backend)
    }
    fn dependents(&self, key: &EquationKey) -> Vec<(crate::connections::ConnId, Quantity)> {
        self.base.dependents(key)
    }
    fn comp_vars(&self) -> Vec<CompVar> {
        self.base.comp_vars()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::components::CompId;
    use crate::connections::{ConnId, Connection, ConnectionBase};
    use crate::fluid::MockFluidBackend;

    #[test]
    fn lmtd_per_section_counterflow() {
        // Hot: 100 -> 50, Cold: 20 -> 70 (counter-flow: cold runs 70->20).
        let (hot, cold) = interpolate_steps(100.0, 50.0, 20.0, 70.0, 2);
        let sections = lmtd_per_section(&hot, &cold).unwrap();
        assert_eq!(sections.len(), 2);
        // All section LMTDs should be positive for a valid profile.
        assert!(sections.iter().all(|v| v.is_finite() && *v > 0.0));
    }

    #[test]
    fn sectioned_ua_residual_evaluates() {
        let mut hx = SectionedHeatExchanger::new(CompId(0), "sec", 4);
        hx.set_ua(1000.0);
        hx.base.base.inl.push(ConnId(0));
        hx.base.base.inl.push(ConnId(1));
        hx.base.base.outl.push(ConnId(2));
        hx.base.base.outl.push(ConnId(3));
        let conns = vec![
            conn(0, 1.0, 1e5, 84006.0),
            conn(1, 2.0, 1e5, 400e3),
            conn(2, 1.0, 1e5, 83006.0),
            conn(3, 2.0, 1e5, 410e3),
        ];
        let b = MockFluidBackend::new();
        let r = hx.eval_residual(&EquationKey::UA, &conns, &b);
        assert!(r.is_some());
    }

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
}
