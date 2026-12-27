//! Turbomachinery components: the steam turbine (with Baumann wetness
//! correction and Stodola's cone law) and the turbo compressor (with 2-D
//! characteristic maps).
//!
//! Mirrors `tespy.components.turbomachinery.steam_turbine` and
//! `turbomachinery.turbocompressor`.

use super::base::{CompId, CompVar, Component, ComponentBase, EquationKey};
use crate::characteristics::CharMap;
use crate::connections::{ConnId, Connection};
use crate::data::SimpleDataContainer;
use crate::fluid::{FluidBackend, MixingRule};
use crate::units::Quantity;

/// A steam turbine with a Baumann wetness correction to the isentropic
/// efficiency and optional Stodola's cone law (`cone`) for offdesign.
///
/// Ports: one fluid inlet, one fluid outlet, optional power outlet.
#[derive(Debug, Clone)]
pub struct SteamTurbine {
    pub base: ComponentBase,
    /// Dry isentropic efficiency.
    pub eta_s_dry: f64,
    /// Baumann coefficient `alpha`.
    pub alpha: f64,
    /// Optional pressure ratio `p_out / p_in`.
    pub pr: Option<f64>,
    /// Optional Stodola cone-law constant `m * sqrt(T_in) / (p_in * sqrt(1 - pr^2))`.
    pub cone: Option<f64>,
    /// Power output, W (negative in TESPy convention).
    pub power: f64,
}

impl SteamTurbine {
    /// Create a steam turbine.
    pub fn new(id: CompId, label: &str) -> Self {
        let mut base = ComponentBase::new(id, label);
        base.params.set("eta_s_dry", SimpleDataContainer::with_value(0.9, 0.9, None));
        base.params.set("alpha", SimpleDataContainer::with_value(1.1, 1.1, None));
        base.params.set("P", SimpleDataContainer::with_value(f64::NAN, f64::NAN, None));
        SteamTurbine {
            base,
            eta_s_dry: 0.9,
            alpha: 1.1,
            pr: None,
            cone: None,
            power: f64::NAN,
        }
    }
    /// Set the dry isentropic efficiency.
    pub fn set_eta_s_dry(&mut self, e: f64) {
        self.eta_s_dry = e;
        self.base.params.set("eta_s_dry", SimpleDataContainer::with_value(e, e, None));
    }
    /// Set the Baumann coefficient.
    pub fn set_alpha(&mut self, a: f64) {
        self.alpha = a;
        self.base.params.set("alpha", SimpleDataContainer::with_value(a, a, None));
    }
    /// Set the pressure ratio `p_out / p_in`.
    pub fn set_pr(&mut self, pr: f64) {
        self.pr = Some(pr);
        self.base.params.set("pr", SimpleDataContainer::with_value(pr, pr, None));
    }
    /// Set Stodola's cone-law constant (activates [`EquationKey::ConeLaw`]).
    pub fn set_cone(&mut self, cone: f64) {
        self.cone = Some(cone);
        self.base.params.set("cone", SimpleDataContainer::with_value(cone, cone, None));
    }
    /// Set the power output (W).
    pub fn set_power(&mut self, power: f64) {
        self.power = power;
        self.base.power = Some(power);
        self.base.params.set("P", SimpleDataContainer::with_value(power, power, None));
    }
    /// Compute Stodola's cone-law constant from the current connected state.
    pub fn calc_cone_const(&self, conns: &[Connection], backend: &dyn FluidBackend) -> Option<f64> {
        let i = &conns[self.base.inlet()?.0];
        let o = &conns[self.base.outlet()?.0];
        stodola_cone_const(i, o, backend)
    }

    /// The average wetness `y_m = ((1 - x_in) + (1 - x_out)) / 2`.
    fn average_wetness(&self, conns: &[Connection], backend: &dyn FluidBackend) -> Option<f64> {
        let i = &conns[self.base.inl.first()?.0];
        let o = &conns[self.base.outl.first()?.0];
        let x_in = steam_quality(i, backend)?;
        let x_out = steam_quality(o, backend)?;
        Some((1.0 - (x_in + x_out) * 0.5).clamp(0.0, 1.0))
    }
}

impl Component for SteamTurbine {
    fn base(&self) -> &ComponentBase {
        &self.base
    }
    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base
    }
    fn kind(&self) -> &str {
        "SteamTurbine"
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
            EquationKey::EtaSWet,
        ];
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
        let i = self.base.inl.first()?;
        let o = self.base.outl.first()?;
        let ci = &conns[i.0];
        let co = &conns[o.0];
        match key {
            EquationKey::MassFlowEquality => Some(ci.base().m - co.base().m),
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
                Some(self.comp_var_value(CompVar::Power) - ci.base().m * (co.base().h - ci.base().h))
            }
            EquationKey::EtaSWet => {
                let h_out_s = isentropic_outlet(ci, co, backend)?;
                let ym = self.average_wetness(conns, backend).unwrap_or(0.0);
                let eta_wet = (self.eta_s_dry * (1.0 - self.alpha * ym)).clamp(0.05, 1.0);
                Some((co.base().h - ci.base().h) - (h_out_s - ci.base().h) * eta_wet)
            }
            EquationKey::PressureRatio => {
                let pr = self.pr?;
                Some(co.base().p - pr * ci.base().p)
            }
            EquationKey::ConeLaw => {
                let cone = self.cone?;
                let c_cur = stodola_cone_const(ci, co, backend)?;
                Some(c_cur - cone)
            }
            _ => None,
        }
    }
    fn dependents(&self, key: &EquationKey) -> Vec<(ConnId, Quantity)> {
        let mut v = Vec::new();
        let i = self.base.inl.first().copied();
        let o = self.base.outl.first().copied();
        match key {
            EquationKey::EtaSWet => {
                if let Some(i) = i {
                    v.push((i, Quantity::Pressure));
                    v.push((i, Quantity::Enthalpy));
                }
                if let Some(o) = o {
                    v.push((o, Quantity::Pressure));
                    v.push((o, Quantity::Enthalpy));
                }
            }
            EquationKey::MassFlowEquality => {
                if let Some(i) = i { v.push((i, Quantity::MassFlow)); }
                if let Some(o) = o { v.push((o, Quantity::MassFlow)); }
            }
            EquationKey::FluidEquality => {}
            EquationKey::EnergyBalance => {
                if let Some(i) = i {
                    v.push((i, Quantity::MassFlow));
                    v.push((i, Quantity::Enthalpy));
                }
                if let Some(o) = o { v.push((o, Quantity::Enthalpy)); }
            }
            EquationKey::PressureRatio => {
                if let Some(i) = i { v.push((i, Quantity::Pressure)); }
                if let Some(o) = o { v.push((o, Quantity::Pressure)); }
            }
            EquationKey::ConeLaw => {
                if let Some(i) = i {
                    v.push((i, Quantity::MassFlow));
                    v.push((i, Quantity::Pressure));
                    v.push((i, Quantity::Enthalpy));
                }
                if let Some(o) = o { v.push((o, Quantity::Pressure)); }
            }
            _ => {}
        }
        v
    }
    fn comp_vars(&self) -> Vec<CompVar> {
        vec![CompVar::Power]
    }
    fn comp_var_value(&self, var: CompVar) -> f64 {
        match var {
            CompVar::Power => self.base.power.unwrap_or(self.power),
            CompVar::Heat => self.base.heat.unwrap_or(f64::NAN),
        }
    }
    fn set_comp_var(&mut self, var: CompVar, value: f64) {
        match var {
            CompVar::Power => {
                self.power = value;
                self.base.power = Some(value);
            }
            CompVar::Heat => {
                self.base.heat = Some(value);
            }
        }
    }
}

/// Compute Stodola's cone-law flow constant `m * sqrt(T_in) / (p_in * sqrt(1 - (p_out/p_in)^2))`.
pub fn stodola_cone_const(
    i: &Connection,
    o: &Connection,
    backend: &dyn FluidBackend,
) -> Option<f64> {
    let p_in = i.base().p;
    let p_out = o.base().p;
    let m = i.base().m;
    if !p_in.is_finite() || !p_out.is_finite() || !m.is_finite() || p_in <= 0.0 {
        return None;
    }
    let t_in = i.temperature(backend)?;
    if !t_in.is_finite() || t_in <= 0.0 {
        return None;
    }
    let pr = (p_out / p_in).clamp(0.0, 0.999999);
    let denom = p_in * (1.0 - pr * pr).max(1e-12).sqrt();
    Some(m * t_in.sqrt() / denom)
}

/// A turbo compressor with 2-D characteristic maps (`CharMap`) for the isentropic
/// efficiency and the pressure ratio as functions of `(igva, m / m_design)`.
///
/// Ports: one fluid inlet, one fluid outlet, optional power inlet.
#[derive(Debug, Clone)]
pub struct TurboCompressor {
    pub base: ComponentBase,
    /// Inlet guide vane angle (control variable, e.g. degrees or normalized).
    pub igva: f64,
    /// Design isentropic efficiency scaling factor.
    pub eta_s: f64,
    /// Design pressure ratio scaling factor.
    pub pr: f64,
    /// Optional fixed pressure ratio constraint.
    pub pr_fixed: Option<f64>,
    /// Design mass flow rate for map normalization, kg/s.
    pub m_design: f64,
    /// Power input, W.
    pub power: f64,
    /// Optional 2-D characteristic map `f(igva, m/m_design) -> eta_s / eta_s_design`.
    pub char_map_eta_s: Option<CharMap>,
    /// Optional 2-D characteristic map `f(igva, m/m_design) -> pr / pr_design`.
    pub char_map_pr: Option<CharMap>,
}

impl TurboCompressor {
    /// Create a turbo compressor.
    pub fn new(id: CompId, label: &str) -> Self {
        let mut base = ComponentBase::new(id, label);
        for name in ["igva", "eta_s", "pr", "P"] {
            base.params.set(name, SimpleDataContainer::with_value(f64::NAN, f64::NAN, None));
        }
        TurboCompressor {
            base,
            igva: f64::NAN,
            eta_s: f64::NAN,
            pr: f64::NAN,
            pr_fixed: None,
            m_design: 1.0,
            power: f64::NAN,
            char_map_eta_s: None,
            char_map_pr: None,
        }
    }
    /// Set the inlet guide vane angle.
    pub fn set_igva(&mut self, igva: f64) {
        self.igva = igva;
        self.base.params.set("igva", SimpleDataContainer::with_value(igva, igva, None));
    }
    /// Set the design/fixed isentropic efficiency.
    pub fn set_eta_s(&mut self, eta_s: f64) {
        self.eta_s = eta_s;
        self.base.params.set("eta_s", SimpleDataContainer::with_value(eta_s, eta_s, None));
    }
    /// Set a fixed pressure ratio.
    pub fn set_pr(&mut self, pr: f64) {
        self.pr = pr;
        self.pr_fixed = Some(pr);
        self.base.params.set("pr", SimpleDataContainer::with_value(pr, pr, None));
    }
    /// Set the design mass flow rate used to normalize `CharMap` lookups.
    pub fn set_m_design(&mut self, m_design: f64) {
        self.m_design = m_design;
    }
    /// Attach a 2-D isentropic efficiency characteristic map (`eta_s = eta_s_design * map(igva, m/m_design)`).
    pub fn set_char_map_eta_s(&mut self, map: CharMap, eta_s_design: f64, m_design: f64) {
        self.char_map_eta_s = Some(map);
        self.eta_s = eta_s_design;
        self.m_design = m_design;
    }
    /// Attach a 2-D pressure-ratio characteristic map (`pr = pr_design * map(igva, m/m_design)`).
    pub fn set_char_map_pr(&mut self, map: CharMap, pr_design: f64, m_design: f64) {
        self.char_map_pr = Some(map);
        self.pr = pr_design;
        self.pr_fixed = None;
        self.m_design = m_design;
    }
    /// Set the power input (W).
    pub fn set_power(&mut self, power: f64) {
        self.power = power;
        self.base.power = Some(power);
        self.base.params.set("P", SimpleDataContainer::with_value(power, power, None));
    }
}

impl Component for TurboCompressor {
    fn base(&self) -> &ComponentBase {
        &self.base
    }
    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base
    }
    fn kind(&self) -> &str {
        "TurboCompressor"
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
        if self.pr_fixed.is_some() {
            keys.push(EquationKey::PressureRatio);
        }
        if !self.igva.is_nan() {
            if self.char_map_eta_s.is_some() || self.eta_s.is_finite() {
                keys.push(EquationKey::CharMapEtaS);
            }
            if self.char_map_pr.is_some() || self.pr_fixed.is_none() {
                keys.push(EquationKey::CharMapPr);
            }
        } else if self.eta_s.is_finite() {
            keys.push(EquationKey::IsentropicEfficiency);
        }
        keys
    }
    fn eval_residual(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        backend: &dyn FluidBackend,
    ) -> Option<f64> {
        let i = self.base.inl.first()?;
        let o = self.base.outl.first()?;
        let ci = &conns[i.0];
        let co = &conns[o.0];
        match key {
            EquationKey::MassFlowEquality => Some(ci.base().m - co.base().m),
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
                Some(self.comp_var_value(CompVar::Power) - ci.base().m * (co.base().h - ci.base().h))
            }
            EquationKey::IsentropicEfficiency => {
                let h_out_s = isentropic_outlet(ci, co, backend)?;
                Some((co.base().h - ci.base().h) * self.eta_s - (h_out_s - ci.base().h))
            }
            EquationKey::CharMapEtaS => {
                let h_out_s = isentropic_outlet(ci, co, backend)?;
                let m_norm = ci.base().m / self.m_design.max(1e-12);
                let map_eta = if let Some(ref map) = self.char_map_eta_s {
                    let f = map.evaluate(self.igva, m_norm).ok()?;
                    let base_eta = if self.eta_s.is_finite() { self.eta_s } else { 1.0 };
                    (base_eta * f).clamp(0.05, 1.0)
                } else {
                    self.base
                        .params
                        .get("char_map_eta_s")
                        .and_then(|d| d.val_si)
                        .filter(|v| v.is_finite())
                        .unwrap_or_else(|| if self.eta_s.is_finite() { self.eta_s } else { 0.8 })
                };
                Some((co.base().h - ci.base().h) * map_eta - (h_out_s - ci.base().h))
            }
            EquationKey::CharMapPr => {
                let pr_actual = co.base().p / ci.base().p;
                let m_norm = ci.base().m / self.m_design.max(1e-12);
                let map_pr = if let Some(ref map) = self.char_map_pr {
                    let f = map.evaluate(self.igva, m_norm).ok()?;
                    let base_pr = if self.pr.is_finite() { self.pr } else { 1.0 };
                    base_pr * f
                } else {
                    self.base
                        .params
                        .get("char_map_pr")
                        .and_then(|d| d.val_si)
                        .filter(|v| v.is_finite())
                        .unwrap_or_else(|| if self.pr.is_finite() { self.pr } else { 1.0 })
                };
                Some(pr_actual - map_pr)
            }
            EquationKey::PressureRatio => {
                let pr = self.pr_fixed?;
                Some(co.base().p - pr * ci.base().p)
            }
            _ => None,
        }
    }
    fn dependents(&self, key: &EquationKey) -> Vec<(ConnId, Quantity)> {
        let mut v = Vec::new();
        let i = self.base.inl.first().copied();
        let o = self.base.outl.first().copied();
        match key {
            EquationKey::CharMapEtaS | EquationKey::IsentropicEfficiency => {
                if let Some(i) = i {
                    v.push((i, Quantity::MassFlow));
                    v.push((i, Quantity::Pressure));
                    v.push((i, Quantity::Enthalpy));
                }
                if let Some(o) = o {
                    v.push((o, Quantity::Pressure));
                    v.push((o, Quantity::Enthalpy));
                }
            }
            EquationKey::CharMapPr => {
                if let Some(i) = i {
                    v.push((i, Quantity::MassFlow));
                    v.push((i, Quantity::Pressure));
                }
                if let Some(o) = o { v.push((o, Quantity::Pressure)); }
            }
            EquationKey::MassFlowEquality => {
                if let Some(i) = i { v.push((i, Quantity::MassFlow)); }
                if let Some(o) = o { v.push((o, Quantity::MassFlow)); }
            }
            EquationKey::FluidEquality => {}
            EquationKey::EnergyBalance => {
                if let Some(i) = i {
                    v.push((i, Quantity::MassFlow));
                    v.push((i, Quantity::Enthalpy));
                }
                if let Some(o) = o { v.push((o, Quantity::Enthalpy)); }
            }
            EquationKey::PressureRatio => {
                if let Some(i) = i { v.push((i, Quantity::Pressure)); }
                if let Some(o) = o { v.push((o, Quantity::Pressure)); }
            }
            _ => {}
        }
        v
    }
    fn comp_vars(&self) -> Vec<CompVar> {
        vec![CompVar::Power]
    }
    fn comp_var_value(&self, var: CompVar) -> f64 {
        match var {
            CompVar::Power => self.base.power.unwrap_or(self.power),
            CompVar::Heat => self.base.heat.unwrap_or(f64::NAN),
        }
    }
    fn set_comp_var(&mut self, var: CompVar, value: f64) {
        match var {
            CompVar::Power => {
                self.power = value;
                self.base.power = Some(value);
            }
            CompVar::Heat => {
                self.base.heat = Some(value);
            }
        }
    }
}

/// Isentropic outlet enthalpy via `FluidBackend::isentropic`.
fn isentropic_outlet(i: &Connection, o: &Connection, backend: &dyn FluidBackend) -> Option<f64> {
    let fluid = i.base().fluid.fluids.first().map(|s| s.as_str())?;
    backend
        .isentropic(fluid, i.base().p, i.base().h, o.base().p, MixingRule::IDEAL_COND)
        .ok()
}

/// Vapour quality `x in [0, 1]` of a connection from saturation enthalpies
/// (`h_pq(p, 0)` and `h_pq(p, 1)`), falling back to phase classification if
/// saturation properties are unavailable (e.g. supercritical or ideal gas).
fn steam_quality(c: &Connection, backend: &dyn FluidBackend) -> Option<f64> {
    let fluid = c.base().fluid.fluids.first().map(|s| s.as_str())?;
    let p = c.base().p;
    let h = c.base().h;
    if let (Ok(h_liq), Ok(h_vap)) = (backend.h_pq(fluid, p, 0.0), backend.h_pq(fluid, p, 1.0)) {
        let dh = h_vap - h_liq;
        if dh.is_finite() && dh > 1e-6 {
            return Some(((h - h_liq) / dh).clamp(0.0, 1.0));
        }
    }
    match backend.phase_ph(fluid, p, h).ok()? {
        crate::fluid::Phase::Liquid => Some(0.0),
        crate::fluid::Phase::Gas => Some(1.0),
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::characteristics::load_default_char_map;
    use crate::connections::{Connection, ConnectionBase};
    use crate::fluid::MockFluidBackend;

    fn conn(id: usize, m: f64, p: f64, h: f64, fluid: &str) -> Connection {
        let mut c = Connection::new(ConnectionBase::new(
            ConnId(id), "c", (CompId(0), "out".into()), (CompId(1), "in".into()),
        ));
        c.base_mut().m = m;
        c.base_mut().p = p;
        c.base_mut().h = h;
        c.base_mut().fluid = crate::data::FluidComposition::from_map(
            &[(fluid.to_string(), 1.0)],
        );
        c
    }

    #[test]
    fn steam_turbine_eta_s_wet_and_cone_evaluate() {
        let mut st = SteamTurbine::new(CompId(0), "st");
        st.base.inl.push(ConnId(0));
        st.base.outl.push(ConnId(1));
        let b = MockFluidBackend::new();
        let conns = vec![
            conn(0, 1.0, 1e6, 3200e3, "water"),
            conn(1, 1.0, 1e5, 2700e3, "water"),
        ];
        let r = st.eval_residual(&EquationKey::EtaSWet, &conns, &b);
        assert!(r.is_some_and(f64::is_finite));
        let c_val = st.calc_cone_const(&conns, &b).unwrap();
        st.set_cone(c_val);
        assert!(st.eval_residual(&EquationKey::ConeLaw, &conns, &b).unwrap().abs() < 1e-12);
    }

    #[test]
    fn turbo_compressor_char_map_evaluates() {
        let mut tc = TurboCompressor::new(CompId(0), "tc");
        tc.base.inl.push(ConnId(0));
        tc.base.outl.push(ConnId(1));
        tc.set_igva(1.0);
        tc.set_char_map_pr(
            load_default_char_map("TurboCompressor", "char_map_pr").unwrap(),
            5.0,
            1.0,
        );
        let b = MockFluidBackend::new();
        let conns = vec![
            conn(0, 1.0, 1e5, 300e3, "air"),
            conn(1, 1.0, 5e5, 450e3, "air"),
        ];
        let r = tc.eval_residual(&EquationKey::CharMapPr, &conns, &b).unwrap();
        assert!(r.abs() < 1e-9, "r={r}");
    }
}
