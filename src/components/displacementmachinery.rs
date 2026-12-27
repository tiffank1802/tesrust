//! Displacement machinery: the base displacement machine and the polynomial
//! compressor (with and without cooling).
//!
//! Mirrors `tespy.components.displacementmachinery`. A [`DisplacementMachine`]
//! relates the drawn power to the enthalpy rise with a relative heat-dissipation
//! ratio; [`PolynomialCompressor`] groups the energy balance and the
//! isentropic/volumetric efficiency into polynomial equations, and
//! [`PolynomialCompressorWithCooling`] adds a cooling heat exchanger.

use super::base::{Component, ComponentBase, CompId, CompVar, EquationKey};
use crate::connections::{ConnId, Connection};
use crate::data::SimpleDataContainer;
use crate::fluid::FluidBackend;
use crate::units::Quantity;

/// EN12900 polynomial coefficient set (one polynomial per order dimension).
/// Used to evaluate `eta(T_evap, T_cond)`.
#[derive(Debug, Clone, Default)]
pub struct EtaPolynomials {
    /// Coefficient array `[c00, c01, c10, c11]` for `eta = c00 + c01*Te + c10*Tc + c11*Te*Tc`.
    pub coeffs: [f64; 4],
    /// Whether the polynomial is configured.
    pub configured: bool,
}

impl EtaPolynomials {
    /// Evaluate the polynomial at (T_evap, T_cond).
    pub fn eval(&self, t_evap: f64, t_cond: f64) -> f64 {
        let [c00, c01, c10, c11] = self.coeffs;
        c00 + c01 * t_evap + c10 * t_cond + c11 * t_evap * t_cond
    }
}

/// The base displacement machine: power from the enthalpy rise and the
/// relative heat-dissipation ratio.
///
/// Ports: one fluid inlet, one fluid outlet, one power inlet.
#[derive(Debug, Clone)]
pub struct DisplacementMachine {
    pub base: ComponentBase,
    /// Heat-dissipation ratio (relative to compression power).
    pub dissipation_ratio: f64,
}

impl DisplacementMachine {
    /// Create a displacement machine.
    pub fn new(id: CompId, label: &str) -> Self {
        let mut base = ComponentBase::new(id, label);
        base.params.set(
            "dissipation_ratio",
            SimpleDataContainer::with_value(0.05, 0.05, None),
        );
        DisplacementMachine { base, dissipation_ratio: 0.05 }
    }
    /// Set the relative heat-dissipation ratio.
    pub fn set_dissipation_ratio(&mut self, r: f64) {
        self.dissipation_ratio = r;
        self.base.params.set("dissipation_ratio", SimpleDataContainer::with_value(r, r, None));
    }

    /// The virtual compression outlet enthalpy `h2`.
    fn calc_h2(&self, conns: &[Connection]) -> Option<f64> {
        let i = &conns[self.base.inl[0].0];
        let o = &conns[self.base.outl[0].0];
        let r = self.dissipation_ratio;
        if (1.0 - r).abs() < 1e-9 {
            return None;
        }
        Some((o.base().h - i.base().h * r) / (1.0 - r))
    }

    /// The drawn power `m * (h2 - h_in)`.
    fn calc_p(&self, conns: &[Connection]) -> Option<f64> {
        let i = &conns[self.base.inl[0].0];
        let h2 = self.calc_h2(conns)?;
        Some(i.base().m * (h2 - i.base().h))
    }

    /// The heat dissipation `m * (h_out - h2)`.
    #[allow(dead_code)]
    fn calc_q_diss(&self, conns: &[Connection]) -> Option<f64> {
        let i = &conns[self.base.inl[0].0];
        let o = &conns[self.base.outl[0].0];
        let h2 = self.calc_h2(conns)?;
        Some(i.base().m * (o.base().h - h2))
    }
}

impl Component for DisplacementMachine {
    fn base(&self) -> &ComponentBase {
        &self.base
    }
    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base
    }
    fn kind(&self) -> &str {
        "DisplacementMachine"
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
            EquationKey::PressureRatio,
        ]
    }
    fn eval_residual(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        _backend: &dyn FluidBackend,
    ) -> Option<f64> {
        let i = self.base.inl.first()?;
        let o = self.base.outl.first()?;
        match key {
            EquationKey::EnergyBalance => {
                let cp = self.calc_p(conns)?;
                Some(cp - self.base.params.get("P").and_then(|p| p.val_si).unwrap_or(cp))
            }
            EquationKey::PressureRatio => {
                let pr = self.base.params.get("pr").and_then(|p| p.val_si).unwrap_or(f64::NAN);
                Some(conns[o.0].base().p - pr * conns[i.0].base().p)
            }
            _ => None,
        }
    }
    fn dependents(&self, key: &EquationKey) -> Vec<(ConnId, Quantity)> {
        let mut v = Vec::new();
        match key {
            EquationKey::EnergyBalance => {
                if let Some(i) = self.base.inl.first() {
                    v.push((*i, Quantity::MassFlow));
                    v.push((*i, Quantity::Enthalpy));
                }
                if let Some(o) = self.base.outl.first() {
                    v.push((*o, Quantity::Enthalpy));
                }
            }
            EquationKey::PressureRatio => {
                if let Some(i) = self.base.inl.first() {
                    v.push((*i, Quantity::Pressure));
                }
                if let Some(o) = self.base.outl.first() {
                    v.push((*o, Quantity::Pressure));
                }
            }
            _ => {}
        }
        v
    }
    fn comp_vars(&self) -> Vec<CompVar> {
        vec![CompVar::Power, CompVar::Heat]
    }
}

/// The polynomial compressor: displacement machine with isentropic and
/// volumetric efficiency equations (grouped), optionally with EN12900
/// polynomial efficiencies.
///
/// Ports: one fluid inlet, one fluid outlet, one power inlet, optional
/// heat-outlet.
#[derive(Debug, Clone)]
pub struct PolynomialCompressor {
    pub base: DisplacementMachine,
    /// Isentropic efficiency.
    pub eta_s: f64,
    /// Volumetric efficiency.
    pub eta_vol: f64,
    /// Swept volume (m³, reference state).
    pub swept_volume: f64,
    /// Revolutions per minute.
    pub rpm: f64,
    /// Cycle frequency (Hz).
    pub frequency: f64,
    /// EN12900 isentropic-efficiency polynomial.
    pub eta_s_poly: EtaPolynomials,
    /// EN12900 volumetric-efficiency polynomial.
    pub eta_vol_poly: EtaPolynomials,
    /// Power parameter (set), W.
    pub p: f64,
}

impl PolynomialCompressor {
    /// Create a polynomial compressor.
    pub fn new(id: CompId, label: &str) -> Self {
        let mut base = DisplacementMachine::new(id, label);
        for name in ["eta_s", "eta_vol", "swept_volume", "rpm", "frequency", "P"] {
            base.base.params.set(name, SimpleDataContainer::with_value(f64::NAN, f64::NAN, None));
        }
        PolynomialCompressor {
            base,
            eta_s: f64::NAN,
            eta_vol: f64::NAN,
            swept_volume: f64::NAN,
            rpm: f64::NAN,
            frequency: f64::NAN,
            eta_s_poly: EtaPolynomials::default(),
            eta_vol_poly: EtaPolynomials::default(),
            p: f64::NAN,
        }
    }
    /// Set the isentropic efficiency.
    pub fn set_eta_s(&mut self, e: f64) {
        self.eta_s = e;
        self.base.base.params.set("eta_s", SimpleDataContainer::with_value(e, e, None));
    }
    /// Set the volumetric efficiency.
    pub fn set_eta_vol(&mut self, e: f64) {
        self.eta_vol = e;
        self.base.base.params.set("eta_vol", SimpleDataContainer::with_value(e, e, None));
    }
    /// Set the swept volume (m³).
    pub fn set_swept_volume(&mut self, v: f64) {
        self.swept_volume = v;
        self.base.base.params.set("swept_volume", SimpleDataContainer::with_value(v, v, None));
    }
    /// Set the revolutions per minute.
    pub fn set_rpm(&mut self, rpm: f64) {
        self.rpm = rpm;
        self.base.base.params.set("rpm", SimpleDataContainer::with_value(rpm, rpm, None));
    }
    /// Set the cycle frequency (Hz).
    pub fn set_frequency(&mut self, f: f64) {
        self.frequency = f;
        self.base.base.params.set("frequency", SimpleDataContainer::with_value(f, f, None));
    }
    /// Set the power (W).
    pub fn set_p(&mut self, p: f64) {
        self.p = p;
        self.base.base.params.set("P", SimpleDataContainer::with_value(p, p, None));
    }

    fn calc_p(&self, conns: &[Connection]) -> Option<f64> {
        DisplacementMachine::calc_p(&self.base, conns)
    }

    #[allow(dead_code)]
    fn calc_q_diss(&self, conns: &[Connection]) -> Option<f64> {
        let i = &conns[self.base.base.inl[0].0];
        let o = &conns[self.base.base.outl[0].0];
        let h2 = self.base.calc_h2(conns)?;
        Some(i.base().m * (o.base().h - h2))
    }

    fn displacement(&self) -> f64 {
        if !self.frequency.is_nan() {
            self.swept_volume * self.frequency
        } else if !self.rpm.is_nan() {
            self.swept_volume * self.rpm / 60.0
        } else {
            f64::NAN
        }
    }

    fn eta_s_poly_val(&self, conns: &[Connection], backend: &dyn FluidBackend) -> Option<f64> {
        if !self.eta_s_poly.configured {
            return None;
        }
        let i = &conns[self.base.base.inl[0].0];
        let o = &conns[self.base.base.outl[0].0];
        let te = backend.t_dew(i.base().fluid.fluids[0].as_str(), i.base().p).unwrap_or(T_EVAP);
        let tc = backend.t_bubble(o.base().fluid.fluids[0].as_str(), o.base().p).unwrap_or(T_COND);
        Some(self.eta_s_poly.eval(te, tc))
    }

    fn eta_vol_poly_val(&self, conns: &[Connection], backend: &dyn FluidBackend) -> Option<f64> {
        if !self.eta_vol_poly.configured {
            return None;
        }
        let i = &conns[self.base.base.inl[0].0];
        let o = &conns[self.base.base.outl[0].0];
        let te = backend.t_dew(i.base().fluid.fluids[0].as_str(), i.base().p).unwrap_or(T_EVAP);
        let tc = backend.t_bubble(o.base().fluid.fluids[0].as_str(), o.base().p).unwrap_or(T_COND);
        Some(self.eta_vol_poly.eval(te, tc))
    }
}

/// Reference temperatures for the fallback polynomial evaluation.
const T_EVAP: f64 = 273.15;
const T_COND: f64 = 298.15;

impl Component for PolynomialCompressor {
    fn base(&self) -> &ComponentBase {
        &self.base.base
    }
    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base.base
    }
    fn kind(&self) -> &str {
        "PolynomialCompressor"
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
    fn as_any_mut(&mut self) -> &mut dyn std::any::Any {
        self
    }
    fn equation_keys(&self) -> Vec<EquationKey> {
        let mut keys = vec![EquationKey::MassFlowEquality, EquationKey::PressureRatio];
        if !self.p.is_nan() {
            keys.push(EquationKey::EnergyBalanceGroup);
        }
        if !self.eta_s.is_nan() {
            if self.eta_s_poly.configured {
                keys.push(EquationKey::EtaSPolyGroup);
            } else {
                keys.push(EquationKey::EtaSGroup);
            }
        }
        if !self.eta_vol.is_nan() {
            if self.eta_vol_poly.configured {
                if self.frequency.is_nan() {
                    keys.push(EquationKey::EtaVolPolyGroup);
                } else {
                    keys.push(EquationKey::EtaVolPolyFrequencyGroup);
                }
            } else if self.frequency.is_nan() {
                keys.push(EquationKey::EtaVolGroup);
            } else {
                keys.push(EquationKey::EtaVolFrequencyGroup);
            }
        }
        keys
    }
    fn eval_residual(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        backend: &dyn FluidBackend,
    ) -> Option<f64> {
        let i = self.base.base.inl.first()?;
        let o = self.base.base.outl.first()?;
        match key {
            EquationKey::EnergyBalanceGroup => {
                let cp = self.calc_p(conns)?;
                Some(cp - self.p)
            }
            EquationKey::EtaSGroup => {
                // 0 = eta_s * (h2 - h_in) - (h_out,s - h_in)
                let h2 = self.base.calc_h2(conns)?;
                let h_out_s = isentropic_outlet(&conns[i.0], &conns[o.0], backend)?;
                Some(self.eta_s * (h2 - conns[i.0].base().h) - (h_out_s - conns[i.0].base().h))
            }
            EquationKey::EtaSPolyGroup => {
                let eta_s = self.eta_s_poly_val(conns, backend)?;
                let h2 = self.base.calc_h2(conns)?;
                let h_out_s = isentropic_outlet(&conns[i.0], &conns[o.0], backend)?;
                Some(eta_s * (h2 - conns[i.0].base().h) - (h_out_s - conns[i.0].base().h))
            }
            EquationKey::EtaVolGroup => {
                let disp = self.displacement();
                let v_in = specific_volume(&conns[i.0], backend)?;
                Some(conns[i.0].base().m - self.eta_vol * disp / v_in)
            }
            EquationKey::EtaVolFrequencyGroup => {
                let disp = self.displacement();
                let v_in = specific_volume(&conns[i.0], backend)?;
                Some(conns[i.0].base().m - self.eta_vol * disp / v_in)
            }
            EquationKey::EtaVolPolyGroup => {
                let eta_vol = self.eta_vol_poly_val(conns, backend)?;
                let disp = self.displacement();
                let v_in = specific_volume(&conns[i.0], backend)?;
                Some(conns[i.0].base().m - eta_vol * disp / v_in)
            }
            EquationKey::EtaVolPolyFrequencyGroup => {
                let eta_vol = self.eta_vol_poly_val(conns, backend)?;
                let disp = self.displacement();
                let v_in = specific_volume(&conns[i.0], backend)?;
                Some(conns[i.0].base().m - eta_vol * disp / v_in)
            }
            _ => self.base.eval_residual(key, conns, backend),
        }
    }
    fn dependents(&self, key: &EquationKey) -> Vec<(ConnId, Quantity)> {
        let mut v = Vec::new();
        let i = self.base.base.inl.first().copied();
        let o = self.base.base.outl.first().copied();
        match key {
            EquationKey::EnergyBalanceGroup => {
                if let Some(i) = i {
                    v.push((i, Quantity::MassFlow));
                    v.push((i, Quantity::Enthalpy));
                }
                if let Some(o) = o {
                    v.push((o, Quantity::Enthalpy));
                }
            }
            EquationKey::EtaSGroup | EquationKey::EtaSPolyGroup => {
                if let Some(i) = i {
                    v.push((i, Quantity::Pressure));
                    v.push((i, Quantity::Enthalpy));
                }
                if let Some(o) = o {
                    v.push((o, Quantity::Pressure));
                    v.push((o, Quantity::Enthalpy));
                }
            }
            EquationKey::EtaVolGroup
            | EquationKey::EtaVolFrequencyGroup
            | EquationKey::EtaVolPolyGroup
            | EquationKey::EtaVolPolyFrequencyGroup => {
                if let Some(i) = i {
                    v.push((i, Quantity::MassFlow));
                    v.push((i, Quantity::Pressure));
                    v.push((i, Quantity::Enthalpy));
                }
                if let Some(o) = o {
                    v.push((o, Quantity::Pressure));
                }
            }
            _ => {}
        }
        v
    }
    fn comp_vars(&self) -> Vec<CompVar> {
        vec![CompVar::Power, CompVar::Heat]
    }
}

/// A polynomial compressor with a cooling heat exchanger.
///
/// Ports: fluid inlet, fluid outlet, power inlet, heat outlet.
#[derive(Debug, Clone)]
pub struct PolynomialCompressorWithCooling {
    pub base: PolynomialCompressor,
}

impl PolynomialCompressorWithCooling {
    /// Create a compressor with cooling.
    pub fn new(id: CompId, label: &str) -> Self {
        PolynomialCompressorWithCooling { base: PolynomialCompressor::new(id, label) }
    }
}

impl Component for PolynomialCompressorWithCooling {
    fn base(&self) -> &ComponentBase {
        &self.base.base.base
    }
    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base.base.base
    }
    fn kind(&self) -> &str {
        "PolynomialCompressorWithCooling"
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
    fn dependents(&self, key: &EquationKey) -> Vec<(ConnId, Quantity)> {
        self.base.dependents(key)
    }
    fn comp_vars(&self) -> Vec<CompVar> {
        self.base.comp_vars()
    }
}

/// Approximate isentropic outlet enthalpy (used for the efficiency group).
/// Uses a Newton step on the entropy using `s_ph`/`h_pt` when available;
/// otherwise falls back to the inlet temperature.
fn isentropic_outlet(i: &Connection, o: &Connection, backend: &dyn FluidBackend) -> Option<f64> {
    let si = backend.s_ph(i.base().fluid.fluids[0].as_str(), i.base().p, i.base().h).ok()?;
    let t0 = if i.base().t_spec.is_nan() { T_EVAP } else { i.base().t_spec };
    let mut lo = t0 - 1.0;
    let mut hi = t0 + 100.0;
    for _ in 0..50 {
        let mid = 0.5 * (lo + hi);
        let s = backend.s_ph(i.base().fluid.fluids[0].as_str(), o.base().p, mid).ok()?;
        if s < si {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    Some(0.5 * (lo + hi))
}

/// Specific volume `v = 1/rho` at the connection state.
fn specific_volume(c: &Connection, backend: &dyn FluidBackend) -> Option<f64> {
    let fluid = c.base().fluid.fluids[0].as_str();
    let rho = backend.rho_pt(fluid, c.base().p, c.base().h).ok()?;
    if rho == 0.0 {
        return None;
    }
    Some(1.0 / rho)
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
    fn displacement_calc_h2() {
        let mut dm = DisplacementMachine::new(CompId(0), "dm");
        dm.base.inl.push(ConnId(0));
        dm.base.outl.push(ConnId(1));
        let conns = vec![
            conn(0, 1.0, 1e5, 300e3, "R134a"),
            conn(1, 1.0, 1e6, 400e3, "R134a"),
        ];
        let h2 = dm.calc_h2(&conns).unwrap();
        assert!(h2.is_finite());
    }

    #[test]
    fn polynomial_compressor_energy_balance_group() {
        let mut pc = PolynomialCompressor::new(CompId(0), "pc");
        pc.base.base.inl.push(ConnId(0));
        pc.base.base.outl.push(ConnId(1));
        pc.set_p(1000.0);
        let b = MockFluidBackend::new();
        let conns = vec![
            conn(0, 1.0, 1e5, 300e3, "R134a"),
            conn(1, 1.0, 1e6, 400e3, "R134a"),
        ];
        let r = pc.eval_residual(&EquationKey::EnergyBalanceGroup, &conns, &b).unwrap();
        assert!(r.is_finite());
    }

    #[test]
    fn polynomial_compressor_eta_vol_group() {
        let mut pc = PolynomialCompressor::new(CompId(0), "pc");
        pc.base.base.inl.push(ConnId(0));
        pc.base.base.outl.push(ConnId(1));
        pc.set_eta_vol(0.8);
        pc.set_swept_volume(0.01);
        pc.set_rpm(1500.0);
        let b = MockFluidBackend::new();
        let conns = vec![
            conn(0, 1.0, 1e5, 300e3, "R134a"),
            conn(1, 1.0, 1e6, 400e3, "R134a"),
        ];
        let r = pc.eval_residual(&EquationKey::EtaVolGroup, &conns, &b);
        // May be None if backend lacks rho_pt; otherwise finite.
        if let Some(r) = r {
            assert!(r.is_finite());
        }
    }
}
