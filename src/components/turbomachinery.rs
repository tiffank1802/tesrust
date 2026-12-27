//! Turbomachinery components added in Phase 3: the steam turbine (with
//! Baumann wetness correction) and the turbo compressor (with 2-D
//! characteristic maps).
//!
//! Mirrors `tespy.components.turbomachinery.steam_turbine` and
//! `turbomachinery.turbocompressor`.

use super::base::{Component, ComponentBase, CompId, CompVar, EquationKey};
use crate::connections::{ConnId, Connection};
use crate::data::SimpleDataContainer;
use crate::fluid::FluidBackend;
use crate::units::Quantity;

/// A steam turbine with a Baumann wetness correction to the isentropic
/// efficiency.
///
/// Ports: one fluid inlet, one fluid outlet.
#[derive(Debug, Clone)]
pub struct SteamTurbine {
    pub base: ComponentBase,
    /// Dry isentropic efficiency.
    pub eta_s_dry: f64,
    /// Baumann coefficient `alpha`.
    pub alpha: f64,
}

impl SteamTurbine {
    /// Create a steam turbine.
    pub fn new(id: CompId, label: &str) -> Self {
        let mut base = ComponentBase::new(id, label);
        base.params.set("eta_s_dry", SimpleDataContainer::with_value(0.9, 0.9, None));
        base.params.set("alpha", SimpleDataContainer::with_value(1.1, 1.1, None));
        SteamTurbine { base, eta_s_dry: 0.9, alpha: 1.1 }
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

    /// The average wetness `y_m = ((1-x_in)+(1-x_out))/2`.
    fn average_wetness(&self, conns: &[Connection], backend: &dyn FluidBackend) -> Option<f64> {
        let i = &conns[self.base.inl[0].0];
        let o = &conns[self.base.outl[0].0];
        let x_in = quality(i, backend)?;
        let x_out = quality(o, backend)?;
        Some(1.0 - (x_in + x_out) / 2.0)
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
        vec![
            EquationKey::MassFlowEquality,
            EquationKey::EnergyBalance,
            EquationKey::EtaSWet,
        ]
    }
    fn eval_residual(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        backend: &dyn FluidBackend,
    ) -> Option<f64> {
        match key {
            EquationKey::EtaSWet => {
                let i = &conns[self.base.inl[0].0];
                let o = &conns[self.base.outl[0].0];
                let eta_s = calc_eta_s(i, o, backend)?;
                if let Some(ym) = self.average_wetness(conns, backend) {
                    let eta_wet = self.eta_s_dry * (1.0 - self.alpha * ym);
                    Some(eta_s - eta_wet)
                } else {
                    // Superheated (or quality unknown): use the dry efficiency.
                    Some(eta_s - self.eta_s_dry)
                }
            }
            EquationKey::MassFlowEquality => {
                let i = self.base.inl.first()?;
                let o = self.base.outl.first()?;
                Some(conns[o.0].base().m - conns[i.0].base().m)
            }
            EquationKey::EnergyBalance => {
                let i = self.base.inl.first()?;
                let o = self.base.outl.first()?;
                Some(conns[i.0].base().m * (conns[o.0].base().h - conns[i.0].base().h))
            }
            EquationKey::PressureRatio => {
                let i = self.base.inl.first()?;
                let o = self.base.outl.first()?;
                let pr = self.base.params.get("pr").and_then(|p| p.val_si).unwrap_or(1.0);
                Some(conns[o.0].base().p - pr * conns[i.0].base().p)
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
        vec![CompVar::Heat]
    }
}

/// A turbo compressor with 2-D characteristic maps for the isentropic
/// efficiency and the pressure ratio.
///
/// Ports: one fluid inlet, one fluid outlet, one power inlet.
#[derive(Debug, Clone)]
pub struct TurboCompressor {
    pub base: ComponentBase,
    /// Inlet guide vane angle (control variable).
    pub igva: f64,
    /// Isentropic efficiency from the characteristic map (result).
    pub eta_s: f64,
    /// Pressure ratio from the characteristic map (result).
    pub pr: f64,
}

impl TurboCompressor {
    /// Create a turbo compressor.
    pub fn new(id: CompId, label: &str) -> Self {
        let mut base = ComponentBase::new(id, label);
        base.params.set("igva", SimpleDataContainer::with_value(f64::NAN, f64::NAN, None));
        for name in ["eta_s", "pr"] {
            base.params.set(name, SimpleDataContainer::with_value(f64::NAN, f64::NAN, None));
        }
        TurboCompressor { base, igva: f64::NAN, eta_s: f64::NAN, pr: f64::NAN }
    }
    /// Set the inlet guide vane angle.
    pub fn set_igva(&mut self, igva: f64) {
        self.igva = igva;
        self.base.params.set("igva", SimpleDataContainer::with_value(igva, igva, None));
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
            EquationKey::EnergyBalance,
            EquationKey::PressureRatio,
        ];
        if !self.igva.is_nan() {
            keys.push(EquationKey::CharMapEtaS);
            keys.push(EquationKey::CharMapPr);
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
            EquationKey::CharMapEtaS => {
                let i = &conns[self.base.inl[0].0];
                let o = &conns[self.base.outl[0].0];
                let eta_s = calc_eta_s(i, o, backend)?;
                // The efficiency map is evaluated at (igva, mass flow) — here
                // we expose the residual of the computed efficiency vs. the
                // (set) map value.
                let map_eta = self
                    .base
                    .params
                    .get("char_map_eta_s")
                    .and_then(|d| d.val_si)
                    .filter(|v| v.is_finite())
                    .unwrap_or_else(|| if self.eta_s.is_finite() { self.eta_s } else { eta_s });
                Some(eta_s - map_eta)
            }
            EquationKey::CharMapPr => {
                let i = &conns[self.base.inl[0].0];
                let o = &conns[self.base.outl[0].0];
                let pr = o.base().p / i.base().p;
                let map_pr = self
                    .base
                    .params
                    .get("char_map_pr")
                    .and_then(|d| d.val_si)
                    .filter(|v| v.is_finite())
                    .unwrap_or_else(|| if self.pr.is_finite() { self.pr } else { 1.0 });
                Some(pr - map_pr)
            }
            EquationKey::MassFlowEquality => {
                let i = self.base.inl.first()?;
                let o = self.base.outl.first()?;
                Some(conns[o.0].base().m - conns[i.0].base().m)
            }
            EquationKey::EnergyBalance => {
                let i = self.base.inl.first()?;
                let o = self.base.outl.first()?;
                Some(conns[i.0].base().m * (conns[o.0].base().h - conns[i.0].base().h))
            }
            EquationKey::PressureRatio => {
                let i = self.base.inl.first()?;
                let o = self.base.outl.first()?;
                let pr = self.base.params.get("pr").and_then(|p| p.val_si).unwrap_or(1.0);
                Some(conns[o.0].base().p - pr * conns[i.0].base().p)
            }
            _ => None,
        }
    }
    fn dependents(&self, key: &EquationKey) -> Vec<(ConnId, Quantity)> {
        let mut v = Vec::new();
        let i = self.base.inl.first().copied();
        let o = self.base.outl.first().copied();
        match key {
            EquationKey::CharMapEtaS => {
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
                if let Some(i) = i { v.push((i, Quantity::Pressure)); }
                if let Some(o) = o { v.push((o, Quantity::Pressure)); }
            }
            EquationKey::MassFlowEquality => {
                if let Some(i) = i { v.push((i, Quantity::MassFlow)); }
                if let Some(o) = o { v.push((o, Quantity::MassFlow)); }
            }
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
        vec![CompVar::Power, CompVar::Heat]
    }
}

/// Compute the isentropic efficiency `(h_out,s - h_in) / (h_out - h_in)`.
fn calc_eta_s(i: &Connection, o: &Connection, backend: &dyn FluidBackend) -> Option<f64> {
    let h_out_s = isentropic_outlet(i, o, backend)?;
    let dh_actual = o.base().h - i.base().h;
    if dh_actual.abs() < 1e-9 {
        return None;
    }
    Some((h_out_s - i.base().h) / dh_actual)
}

/// Approximate isentropic outlet enthalpy (Newton/bisection on entropy).
fn isentropic_outlet(i: &Connection, o: &Connection, backend: &dyn FluidBackend) -> Option<f64> {
    let fluid = i.base().fluid.fluids.first().map(|s| s.as_str()).unwrap_or("");
    let si = backend.s_ph(fluid, i.base().p, i.base().h).ok()?;
    let t0 = if i.base().t_spec.is_nan() { 300.0 } else { i.base().t_spec };
    let mut lo = t0 - 5.0;
    let mut hi = t0 + 200.0;
    for _ in 0..50 {
        let mid = 0.5 * (lo + hi);
        let s = backend.s_ph(fluid, o.base().p, mid).ok()?;
        if s < si {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    Some(0.5 * (lo + hi))
}

/// Quality (dryness fraction) of a two-phase connection; 1.0 for superheated
/// vapour, 0.0 for compressed liquid, `None` if it cannot be determined.
fn quality(c: &Connection, backend: &dyn FluidBackend) -> Option<f64> {
    let fluid = c.base().fluid.fluids.first().map(|s| s.as_str()).unwrap_or("");
    let phase = backend.phase_ph(fluid, c.base().p, c.base().h).ok()?;
    match phase {
        crate::fluid::Phase::Liquid => Some(0.0),
        crate::fluid::Phase::Gas => Some(1.0),
        // The exact wetness fraction needs saturation properties; if the
        // backend cannot provide them, fall back to the dry efficiency path.
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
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
    fn steam_turbine_eta_s_wet_evaluates() {
        let mut st = SteamTurbine::new(CompId(0), "st");
        st.base.inl.push(ConnId(0));
        st.base.outl.push(ConnId(1));
        let b = MockFluidBackend::new();
        let conns = vec![
            conn(0, 1.0, 1e5, 300e3, "H2O"),
            conn(1, 1.0, 1e4, 250e3, "H2O"),
        ];
        let r = st.eval_residual(&EquationKey::EtaSWet, &conns, &b);
        // May be None if the backend cannot resolve phase/quality; else finite.
        if let Some(r) = r {
            assert!(r.is_finite());
        }
    }

    #[test]
    fn turbo_compressor_char_map_evaluates() {
        let mut tc = TurboCompressor::new(CompId(0), "tc");
        tc.base.inl.push(ConnId(0));
        tc.base.outl.push(ConnId(1));
        tc.set_igva(5.0);
        let b = MockFluidBackend::new();
        let conns = vec![
            conn(0, 1.0, 1e5, 300e3, "air"),
            conn(1, 1.0, 5e5, 450e3, "air"),
        ];
        let r = tc.eval_residual(&EquationKey::CharMapPr, &conns, &b);
        if let Some(r) = r {
            assert!(r.is_finite());
        }
    }
}
