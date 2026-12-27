//! Two-sided heat exchangers.
//!
//! Mirrors `tespy.components.heat_exchangers`. The [`HeatExchanger`] base
//! implements the counter-flow two-sided equations (§5.1–5.2 of PARITY.md):
//! the structural energy balance, the `UA` equation, the terminal temperature
//! differences (`ttd_u`/`ttd_l`/`ttd_min`) and the effectiveness equations.
//! The shared [`smoothed_lmtd`] helper reproduces TESPy's continuous LMTD.
//!
//! Ports: `in1`, `in2` (hot/cold inlet), `out1`, `out2` (hot/cold outlet),
//! stored in the base's `inl`/`outl` vectors as `[in1, in2]` / `[out1, out2]`.

use super::base::{Component, ComponentBase, CompId, CompVar, EquationKey};
use crate::characteristics::CharLine;
use crate::connections::{ConnId, Connection};
use crate::data::SimpleDataContainer;
use crate::fluid::FluidBackend;
use crate::units::Quantity;

/// Smoothed-LMTD constants (TESPy `_LMTD_SMOOTHING_EPS` / `_XI`).
const LMTD_SMOOTHING_EPS: f64 = 0.001;
const LMTD_SMOOTHING_XI: f64 = 5.0;

/// Continuous logarithmic mean temperature difference.
///
/// Reproduces `tespy.components.heat_exchangers.base.smoothed_lmtd`: the
/// standard LMTD when both terminal differences exceed `eps`, otherwise a
/// linear extrapolation with slope `xi` so the value stays continuous even at
/// `ΔT ≤ 0`.
pub fn smoothed_lmtd(td_a: f64, td_b: f64) -> f64 {
    let eps = LMTD_SMOOTHING_EPS;
    let xi = LMTD_SMOOTHING_XI;
    if td_a > eps && td_b > eps {
        if (td_a - td_b).abs() < 1e-9 {
            return (td_a + td_b) / 2.0;
        }
        return (td_a - td_b) / (td_a / td_b).ln();
    }
    if td_a > eps {
        return (td_a - eps) / ((td_a / eps).ln() * (1.0 - xi * (td_b - eps)));
    }
    if td_b > eps {
        return (td_b - eps) / ((td_b / eps).ln() * (1.0 - xi * (td_a - eps)));
    }
    eps / ((1.0 - xi * (td_a - eps)) * (1.0 - xi * (td_b - eps)))
}

/// The counter-flow two-sided heat exchanger.
#[derive(Debug, Clone)]
pub struct HeatExchanger {
    pub base: ComponentBase,
    /// Heat flow `Q`, W (hot-side energy change).
    pub q: f64,
    /// Heat-transfer coefficient × area, W/K.
    pub ua: f64,
    /// Optional offdesign `UA_char` curve `UA = ua_design * f(m_in1 / m_design)`.
    pub ua_char: Option<CharLine>,
    /// Design `UA` (W/K) used with `ua_char`.
    pub ua_design: f64,
    /// Design hot-side mass flow (kg/s) used with `ua_char`.
    pub m_design: f64,
    /// Hot-side pressure ratio `p_out1 / p_in1` (optional).
    pub pr1: Option<f64>,
    /// Cold-side pressure ratio `p_out2 / p_in2` (optional).
    pub pr2: Option<f64>,
    /// Upper terminal temperature difference, K.
    pub ttd_u: f64,
    /// Lower terminal temperature difference, K.
    pub ttd_l: f64,
    /// Minimum terminal temperature difference, K.
    pub ttd_min: f64,
    /// Hot-side effectiveness.
    pub eff_hot: f64,
    /// Cold-side effectiveness.
    pub eff_cold: f64,
    /// Maximum effectiveness.
    pub eff_max: f64,
}

impl HeatExchanger {
    /// Create a heat exchanger.
    pub fn new(id: CompId, label: &str) -> Self {
        let mut base = ComponentBase::new(id, label);
        for (name, _) in [
            ("Q", CompVar::Heat),
            ("UA", CompVar::Power),
            ("ttd_u", CompVar::Power),
            ("ttd_l", CompVar::Power),
            ("ttd_min", CompVar::Power),
            ("eff_hot", CompVar::Power),
            ("eff_cold", CompVar::Power),
            ("eff_max", CompVar::Power),
        ] {
            base.params.set(name, SimpleDataContainer::with_value(f64::NAN, f64::NAN, None));
        }
        HeatExchanger {
            base,
            q: f64::NAN,
            ua: f64::NAN,
            ua_char: None,
            ua_design: f64::NAN,
            m_design: 1.0,
            pr1: None,
            pr2: None,
            ttd_u: f64::NAN,
            ttd_l: f64::NAN,
            ttd_min: f64::NAN,
            eff_hot: f64::NAN,
            eff_cold: f64::NAN,
            eff_max: f64::NAN,
        }
    }

    /// Set the heat flow `Q` (W).
    pub fn set_q(&mut self, q: f64) {
        self.q = q;
        self.base.heat = Some(q);
        self.base.params.set("Q", SimpleDataContainer::with_value(q, q, None));
    }
    /// Set `UA` (W/K).
    pub fn set_ua(&mut self, ua: f64) {
        self.ua = ua;
        self.ua_char = None;
        self.base.params.set("UA", SimpleDataContainer::with_value(ua, ua, None));
    }
    /// Set offdesign `UA` characteristic curve `UA = ua_design * line(m_in1 / m_design)`.
    pub fn set_ua_char(&mut self, line: CharLine, ua_design: f64, m_design: f64) {
        self.ua = f64::NAN;
        self.ua_char = Some(line);
        self.ua_design = ua_design;
        self.m_design = m_design;
    }
    /// Set hot-side pressure ratio `p_out1 / p_in1`.
    pub fn set_pr1(&mut self, pr1: f64) {
        self.pr1 = Some(pr1);
        self.base.params.set("pr1", SimpleDataContainer::with_value(pr1, pr1, None));
    }
    /// Set cold-side pressure ratio `p_out2 / p_in2`.
    pub fn set_pr2(&mut self, pr2: f64) {
        self.pr2 = Some(pr2);
        self.base.params.set("pr2", SimpleDataContainer::with_value(pr2, pr2, None));
    }
    /// Compute current `UA = -Q / LMTD` (W/K) from attached connections.
    pub fn calc_ua(&self, conns: &[Connection], backend: &dyn FluidBackend) -> Option<f64> {
        let i1 = self.base.inl.first()?.0;
        let i2 = self.base.inl.get(1)?.0;
        let o1 = self.base.outl.first()?.0;
        let o2 = self.base.outl.get(1)?.0;
        let lmtd = Self::lmtd(conns, i1, i2, o1, o2, backend)?;
        if lmtd.abs() < 1e-12 {
            return None;
        }
        Some(-Self::q_hot(conns, i1, o1) / lmtd)
    }
    /// Set `ttd_u` (K).
    pub fn set_ttd_u(&mut self, t: f64) {
        self.ttd_u = t;
        self.base.params.set("ttd_u", SimpleDataContainer::with_value(t, t, None));
    }
    /// Set `ttd_l` (K).
    pub fn set_ttd_l(&mut self, t: f64) {
        self.ttd_l = t;
        self.base.params.set("ttd_l", SimpleDataContainer::with_value(t, t, None));
    }
    /// Set `ttd_min` (K).
    pub fn set_ttd_min(&mut self, t: f64) {
        self.ttd_min = t;
        self.base.params.set("ttd_min", SimpleDataContainer::with_value(t, t, None));
    }
    /// Set the hot-side effectiveness.
    pub fn set_eff_hot(&mut self, e: f64) {
        self.eff_hot = e;
        self.base.params.set("eff_hot", SimpleDataContainer::with_value(e, e, None));
    }
    /// Set the cold-side effectiveness.
    pub fn set_eff_cold(&mut self, e: f64) {
        self.eff_cold = e;
        self.base.params.set("eff_cold", SimpleDataContainer::with_value(e, e, None));
    }
    /// Set the maximum effectiveness.
    pub fn set_eff_max(&mut self, e: f64) {
        self.eff_max = e;
        self.base.params.set("eff_max", SimpleDataContainer::with_value(e, e, None));
    }

    /// Hot-side heat flow `Q = m_in1·(h_out1 - h_in1)`.
    fn q_hot(conns: &[Connection], i1: usize, o1: usize) -> f64 {
        conns[i1].base().m * (conns[o1].base().h - conns[i1].base().h)
    }

    /// The two terminal temperature differences `(ttd_u, ttd_l)` from the
    /// current connection temperatures.
    fn ttds(conns: &[Connection], i1: usize, i2: usize, o1: usize, o2: usize, backend: &dyn FluidBackend) -> Option<(f64, f64)> {
        let t_i1 = conns[i1].temperature(backend)?;
        let t_i2 = conns[i2].temperature(backend)?;
        let t_o1 = conns[o1].temperature(backend)?;
        let t_o2 = conns[o2].temperature(backend)?;
        Some((t_i1 - t_o2, t_o1 - t_i2))
    }

    /// The LMTD from the current terminal differences.
    fn lmtd(conns: &[Connection], i1: usize, i2: usize, o1: usize, o2: usize, backend: &dyn FluidBackend) -> Option<f64> {
        let (td_u, td_l) = Self::ttds(conns, i1, i2, o1, o2, backend)?;
        Some(smoothed_lmtd(td_u, td_l))
    }

    /// Maximum hot-side enthalpy decrease: `h(p_out1, T_in2) - h_in1`.
    fn dh_max_hot(conns: &[Connection], i1: usize, i2: usize, o1: usize, backend: &dyn FluidBackend) -> Option<f64> {
        let o1c = &conns[o1];
        let i2c = &conns[i2];
        let t_in2 = i2c.temperature(backend)?;
        let fluid = o1c.base().fluid.fluids.first()?;
        let h_at = backend.h_pt(fluid, o1c.base().p, t_in2).ok()?;
        Some(h_at - conns[i1].base().h)
    }

    /// Maximum cold-side enthalpy increase: `h(p_out2, T_in1) - h_in2`.
    fn dh_max_cold(conns: &[Connection], i1: usize, i2: usize, o2: usize, backend: &dyn FluidBackend) -> Option<f64> {
        let o2c = &conns[o2];
        let i1c = &conns[i1];
        let t_in1 = i1c.temperature(backend)?;
        let fluid = o2c.base().fluid.fluids.first()?;
        let h_at = backend.h_pt(fluid, o2c.base().p, t_in1).ok()?;
        Some(h_at - conns[i2].base().h)
    }
}

impl Component for HeatExchanger {
    fn base(&self) -> &ComponentBase {
        &self.base
    }
    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base
    }
    fn kind(&self) -> &str {
        "HeatExchanger"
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
            EquationKey::EnergyBalanceConstraints,
        ];
        if !self.ua.is_nan() {
            keys.push(EquationKey::UA);
        }
        if self.ua_char.is_some() {
            keys.push(EquationKey::UAChar);
        }
        if self.pr1.is_some() || self.pr2.is_some() {
            keys.push(EquationKey::PressureRatio);
        }
        if !self.ttd_u.is_nan() {
            keys.push(EquationKey::TtdU);
        }
        if !self.ttd_l.is_nan() {
            keys.push(EquationKey::TtdL);
        }
        if !self.ttd_min.is_nan() {
            keys.push(EquationKey::TtdMin);
        }
        if !self.eff_hot.is_nan() {
            keys.push(EquationKey::EffHot);
        }
        if !self.eff_cold.is_nan() {
            keys.push(EquationKey::EffCold);
        }
        if !self.eff_max.is_nan() {
            keys.push(EquationKey::EffMax);
        }
        keys
    }

    fn eval_residual(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        backend: &dyn FluidBackend,
    ) -> Option<f64> {
        // inl = [in1, in2], outl = [out1, out2]
        let i1 = self.base.inl.first()?;
        let i2 = self.base.inl.get(1)?;
        let o1 = self.base.outl.first()?;
        let o2 = self.base.outl.get(1)?;
        let (i1, i2, o1, o2) = (i1.0, i2.0, o1.0, o2.0);

        match key {
            EquationKey::MassFlowEquality => Some(conns[i1].base().m - conns[o1].base().m),
            EquationKey::EnergyBalance => {
                let q = self.base.heat.unwrap_or(self.q);
                Some(q - Self::q_hot(conns, i1, o1))
            }
            EquationKey::EnergyBalanceConstraints => Some(
                conns[i1].base().m * (conns[o1].base().h - conns[i1].base().h)
                    + conns[i2].base().m * (conns[o2].base().h - conns[i2].base().h),
            ),
            EquationKey::UA => {
                let q = Self::q_hot(conns, i1, o1);
                let lmtd = Self::lmtd(conns, i1, i2, o1, o2, backend)?;
                Some(q + self.ua * lmtd)
            }
            EquationKey::UAChar => {
                let line = self.ua_char.as_ref()?;
                let q = Self::q_hot(conns, i1, o1);
                let lmtd = Self::lmtd(conns, i1, i2, o1, o2, backend)?;
                let f = line.evaluate(conns[i1].base().m / self.m_design.max(1e-12)).ok()?;
                Some(q + self.ua_design * f * lmtd)
            }
            EquationKey::PressureRatio => {
                if let Some(pr1) = self.pr1 {
                    Some(conns[o1].base().p - pr1 * conns[i1].base().p)
                } else {
                    let pr2 = self.pr2?;
                    Some(conns[o2].base().p - pr2 * conns[i2].base().p)
                }
            }
            EquationKey::TtdU => {
                let (td_u, _) = Self::ttds(conns, i1, i2, o1, o2, backend)?;
                Some(self.ttd_u - td_u)
            }
            EquationKey::TtdL => {
                let (_, td_l) = Self::ttds(conns, i1, i2, o1, o2, backend)?;
                Some(self.ttd_l - td_l)
            }
            EquationKey::TtdMin => {
                let (td_u, td_l) = Self::ttds(conns, i1, i2, o1, o2, backend)?;
                Some(self.ttd_min - td_u.min(td_l))
            }
            EquationKey::EffHot => {
                let dh_max = Self::dh_max_hot(conns, i1, i2, o1, backend)?;
                Some(self.eff_hot * dh_max - (conns[o1].base().h - conns[i1].base().h))
            }
            EquationKey::EffCold => {
                let dh_max = Self::dh_max_cold(conns, i1, i2, o2, backend)?;
                Some(self.eff_cold * dh_max - (conns[o2].base().h - conns[i2].base().h))
            }
            EquationKey::EffMax => {
                let dh_hot = Self::dh_max_hot(conns, i1, i2, o1, backend)?;
                let dh_cold = Self::dh_max_cold(conns, i1, i2, o2, backend)?;
                let eff_hot = (conns[o1].base().h - conns[i1].base().h) / dh_hot;
                let eff_cold = (conns[o2].base().h - conns[i2].base().h) / dh_cold;
                Some(self.eff_max - eff_hot.max(eff_cold))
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
        if *key == EquationKey::MassFlowEquality {
            let (Some(i1), Some(i2), Some(o1), Some(o2)) = (
                self.base.inl.first(),
                self.base.inl.get(1),
                self.base.outl.first(),
                self.base.outl.get(1),
            ) else {
                return Vec::new();
            };
            return vec![
                conns[i1.0].base().m - conns[o1.0].base().m,
                conns[i2.0].base().m - conns[o2.0].base().m,
            ];
        }
        if *key == EquationKey::PressureRatio {
            let (Some(i1), Some(i2), Some(o1), Some(o2)) = (
                self.base.inl.first(),
                self.base.inl.get(1),
                self.base.outl.first(),
                self.base.outl.get(1),
            ) else {
                return Vec::new();
            };
            let mut out = Vec::new();
            if let Some(pr1) = self.pr1 {
                out.push(conns[o1.0].base().p - pr1 * conns[i1.0].base().p);
            }
            if let Some(pr2) = self.pr2 {
                out.push(conns[o2.0].base().p - pr2 * conns[i2.0].base().p);
            }
            return out;
        }
        self.eval_residual(key, conns, backend).into_iter().collect()
    }

    fn eval_jacobian_row(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        _backend: &dyn FluidBackend,
    ) -> Option<super::base::AnalyticJacobianRow> {
        let i1 = *self.base.inl.first()?;
        let i2 = *self.base.inl.get(1)?;
        let o1 = *self.base.outl.first()?;
        let o2 = *self.base.outl.get(1)?;
        let c_i1 = conns[i1.0].base();
        let c_i2 = conns[i2.0].base();
        let c_o1 = conns[o1.0].base();
        let c_o2 = conns[o2.0].base();
        match key {
            EquationKey::EnergyBalance => Some((
                vec![
                    (i1, Quantity::MassFlow, -(c_o1.h - c_i1.h)),
                    (i1, Quantity::Enthalpy, c_i1.m),
                    (o1, Quantity::Enthalpy, -c_i1.m),
                ],
                Some((CompVar::Heat, 1.0)),
            )),
            EquationKey::EnergyBalanceConstraints => Some((
                vec![
                    (i1, Quantity::MassFlow, c_o1.h - c_i1.h),
                    (i1, Quantity::Enthalpy, -c_i1.m),
                    (o1, Quantity::Enthalpy, c_i1.m),
                    (i2, Quantity::MassFlow, c_o2.h - c_i2.h),
                    (i2, Quantity::Enthalpy, -c_i2.m),
                    (o2, Quantity::Enthalpy, c_i2.m),
                ],
                None,
            )),
            _ => None,
        }
    }

    fn eval_jacobian_rows(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        backend: &dyn FluidBackend,
    ) -> Option<Vec<super::base::AnalyticJacobianRow>> {
        let i1 = *self.base.inl.first()?;
        let i2 = *self.base.inl.get(1)?;
        let o1 = *self.base.outl.first()?;
        let o2 = *self.base.outl.get(1)?;
        match key {
            EquationKey::MassFlowEquality => Some(vec![
                (vec![(i1, Quantity::MassFlow, 1.0), (o1, Quantity::MassFlow, -1.0)], None),
                (vec![(i2, Quantity::MassFlow, 1.0), (o2, Quantity::MassFlow, -1.0)], None),
            ]),
            EquationKey::PressureRatio => {
                let mut rows = Vec::new();
                if let Some(pr1) = self.pr1 {
                    rows.push((
                        vec![(i1, Quantity::Pressure, -pr1), (o1, Quantity::Pressure, 1.0)],
                        None,
                    ));
                }
                if let Some(pr2) = self.pr2 {
                    rows.push((
                        vec![(i2, Quantity::Pressure, -pr2), (o2, Quantity::Pressure, 1.0)],
                        None,
                    ));
                }
                if rows.is_empty() {
                    None
                } else {
                    Some(rows)
                }
            }
            _ => self.eval_jacobian_row(key, conns, backend).map(|r| vec![r]),
        }
    }

    fn dependents(
        &self,
        key: &EquationKey,
    ) -> Vec<(crate::connections::ConnId, Quantity)> {
        let i1 = self.base.inl.first().copied();
        let i2 = self.base.inl.get(1).copied();
        let o1 = self.base.outl.first().copied();
        let o2 = self.base.outl.get(1).copied();
        let all = |conn: Option<ConnId>, qty: Quantity, v: &mut Vec<_>| {
            if let Some(c) = conn {
                v.push((c, qty));
            }
        };
        match key {
            EquationKey::MassFlowEquality => {
                let mut v = Vec::new();
                all(i1, Quantity::MassFlow, &mut v);
                all(o1, Quantity::MassFlow, &mut v);
                all(i2, Quantity::MassFlow, &mut v);
                all(o2, Quantity::MassFlow, &mut v);
                v
            }
            EquationKey::EnergyBalance => {
                let mut v = Vec::new();
                all(i1, Quantity::MassFlow, &mut v);
                all(i1, Quantity::Enthalpy, &mut v);
                all(o1, Quantity::Enthalpy, &mut v);
                v
            }
            EquationKey::EnergyBalanceConstraints => {
                let mut v = Vec::new();
                all(i1, Quantity::MassFlow, &mut v);
                all(i1, Quantity::Enthalpy, &mut v);
                all(o1, Quantity::Enthalpy, &mut v);
                all(i2, Quantity::MassFlow, &mut v);
                all(i2, Quantity::Enthalpy, &mut v);
                all(o2, Quantity::Enthalpy, &mut v);
                v
            }
            EquationKey::UA
            | EquationKey::UAChar
            | EquationKey::EffHot
            | EquationKey::EffCold
            | EquationKey::EffMax => {
                let mut v = Vec::new();
                all(i1, Quantity::MassFlow, &mut v);
                all(i1, Quantity::Pressure, &mut v);
                all(i1, Quantity::Enthalpy, &mut v);
                all(o1, Quantity::Pressure, &mut v);
                all(o1, Quantity::Enthalpy, &mut v);
                all(i2, Quantity::Pressure, &mut v);
                all(i2, Quantity::Enthalpy, &mut v);
                all(o2, Quantity::Pressure, &mut v);
                all(o2, Quantity::Enthalpy, &mut v);
                v
            }
            EquationKey::TtdU => {
                let mut v = Vec::new();
                all(i1, Quantity::Pressure, &mut v);
                all(i1, Quantity::Enthalpy, &mut v);
                all(o2, Quantity::Pressure, &mut v);
                all(o2, Quantity::Enthalpy, &mut v);
                v
            }
            EquationKey::TtdL => {
                let mut v = Vec::new();
                all(i2, Quantity::Pressure, &mut v);
                all(i2, Quantity::Enthalpy, &mut v);
                all(o1, Quantity::Pressure, &mut v);
                all(o1, Quantity::Enthalpy, &mut v);
                v
            }
            EquationKey::TtdMin => {
                let mut v = Vec::new();
                all(i1, Quantity::Pressure, &mut v);
                all(i1, Quantity::Enthalpy, &mut v);
                all(o1, Quantity::Pressure, &mut v);
                all(o1, Quantity::Enthalpy, &mut v);
                all(i2, Quantity::Pressure, &mut v);
                all(i2, Quantity::Enthalpy, &mut v);
                all(o2, Quantity::Pressure, &mut v);
                all(o2, Quantity::Enthalpy, &mut v);
                v
            }
            EquationKey::PressureRatio => {
                let mut v = Vec::new();
                if self.pr1.is_some() {
                    all(i1, Quantity::Pressure, &mut v);
                    all(o1, Quantity::Pressure, &mut v);
                }
                if self.pr2.is_some() {
                    all(i2, Quantity::Pressure, &mut v);
                    all(o2, Quantity::Pressure, &mut v);
                }
                v
            }
            _ => Vec::new(),
        }
    }

    fn comp_vars(&self) -> Vec<CompVar> {
        vec![CompVar::Heat]
    }

    fn comp_var_value(&self, var: CompVar) -> f64 {
        match var {
            CompVar::Heat => self.base.heat.unwrap_or(self.q),
            CompVar::Power => self.base.power.unwrap_or(f64::NAN),
        }
    }

    fn set_comp_var(&mut self, var: CompVar, value: f64) {
        match var {
            CompVar::Heat => {
                self.q = value;
                self.base.heat = Some(value);
            }
            CompVar::Power => {
                self.base.power = Some(value);
            }
        }
    }
}

/// A counter-flow heat exchanger with subcooling (condenser).
#[derive(Debug, Clone)]
pub struct Condenser {
    pub base: HeatExchanger,
    /// Subcooling temperature, K.
    pub subcooling: f64,
}

impl Condenser {
    /// Create a condenser.
    pub fn new(id: CompId, label: &str) -> Self {
        let mut base = HeatExchanger::new(id, label);
        base.base.params.set("subcooling", SimpleDataContainer::with_value(f64::NAN, f64::NAN, None));
        Condenser { base, subcooling: f64::NAN }
    }
    /// Set the subcooling.
    pub fn set_subcooling(&mut self, t: f64) {
        self.subcooling = t;
        self.base.base.params.set("subcooling", SimpleDataContainer::with_value(t, t, None));
    }
}

impl Component for Condenser {
    fn base(&self) -> &ComponentBase {
        &self.base.base
    }
    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base.base
    }
    fn kind(&self) -> &str {
        "Condenser"
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
    fn as_any_mut(&mut self) -> &mut dyn std::any::Any {
        self
    }
    fn equation_keys(&self) -> Vec<EquationKey> {
        let mut keys = self.base.equation_keys();
        if !self.subcooling.is_nan() {
            keys.push(EquationKey::Subcooling);
        }
        keys
    }
    fn eval_residual(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        backend: &dyn FluidBackend,
    ) -> Option<f64> {
        if *key == EquationKey::Subcooling {
            // Subcooling: hot-side outlet is subcooled below saturation.
            let o1 = self.base.base.outl.first()?;
            let o2 = self.base.base.outl.get(1)?;
            let t_o1 = conns[o1.0].temperature(backend)?;
            let t_o2 = conns[o2.0].temperature(backend)?;
            Some(self.subcooling - (t_o2 - t_o1))
        } else {
            self.base.eval_residual(key, conns, backend)
        }
    }
    fn eval_residuals(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        backend: &dyn FluidBackend,
    ) -> Vec<f64> {
        if *key == EquationKey::Subcooling {
            self.eval_residual(key, conns, backend).into_iter().collect()
        } else {
            self.base.eval_residuals(key, conns, backend)
        }
    }
    fn eval_jacobian_row(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        backend: &dyn FluidBackend,
    ) -> Option<super::base::AnalyticJacobianRow> {
        if *key == EquationKey::Subcooling {
            None
        } else {
            self.base.eval_jacobian_row(key, conns, backend)
        }
    }
    fn eval_jacobian_rows(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        backend: &dyn FluidBackend,
    ) -> Option<Vec<super::base::AnalyticJacobianRow>> {
        if *key == EquationKey::Subcooling {
            None
        } else {
            self.base.eval_jacobian_rows(key, conns, backend)
        }
    }
    fn dependents(&self, key: &EquationKey) -> Vec<(crate::connections::ConnId, Quantity)> {
        if *key == EquationKey::Subcooling {
            let mut v = Vec::new();
            if let Some(o1) = self.base.base.outl.first().copied() {
                v.push((o1, Quantity::Pressure));
                v.push((o1, Quantity::Enthalpy));
            }
            if let Some(o2) = self.base.base.outl.get(1).copied() {
                v.push((o2, Quantity::Pressure));
                v.push((o2, Quantity::Enthalpy));
            }
            v
        } else {
            self.base.dependents(key)
        }
    }
    fn comp_vars(&self) -> Vec<CompVar> {
        self.base.comp_vars()
    }
    fn comp_var_value(&self, var: CompVar) -> f64 {
        self.base.comp_var_value(var)
    }
    fn set_comp_var(&mut self, var: CompVar, value: f64) {
        self.base.set_comp_var(var, value);
    }
}

/// A heat exchanger that desuperheats the hot side without condensing it.
#[derive(Debug, Clone)]
pub struct Desuperheater {
    pub base: HeatExchanger,
}

impl Desuperheater {
    /// Create a desuperheater.
    pub fn new(id: CompId, label: &str) -> Self {
        Desuperheater { base: HeatExchanger::new(id, label) }
    }
}

impl Component for Desuperheater {
    fn base(&self) -> &ComponentBase {
        &self.base.base
    }
    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base.base
    }
    fn kind(&self) -> &str {
        "Desuperheater"
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
    fn as_any_mut(&mut self) -> &mut dyn std::any::Any {
        self
    }
    fn equation_keys(&self) -> Vec<EquationKey> {
        let mut keys = self.base.equation_keys();
        keys.push(EquationKey::SaturatedGas);
        keys
    }
    fn eval_residual(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        backend: &dyn FluidBackend,
    ) -> Option<f64> {
        if *key == EquationKey::SaturatedGas {
            // Force the hot-side outlet to saturated vapour.
            let o1 = self.base.base.outl.first()?;
            let c = &conns[o1.0];
            let fluid = c.base().fluid.fluids.first()?;
            let h_sat_vap = backend.h_pq(fluid, c.base().p, 1.0).ok()?;
            Some(h_sat_vap - c.base().h)
        } else {
            self.base.eval_residual(key, conns, backend)
        }
    }
    fn eval_residuals(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        backend: &dyn FluidBackend,
    ) -> Vec<f64> {
        if *key == EquationKey::SaturatedGas {
            self.eval_residual(key, conns, backend).into_iter().collect()
        } else {
            self.base.eval_residuals(key, conns, backend)
        }
    }
    fn eval_jacobian_row(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        backend: &dyn FluidBackend,
    ) -> Option<super::base::AnalyticJacobianRow> {
        if *key == EquationKey::SaturatedGas {
            None
        } else {
            self.base.eval_jacobian_row(key, conns, backend)
        }
    }
    fn eval_jacobian_rows(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        backend: &dyn FluidBackend,
    ) -> Option<Vec<super::base::AnalyticJacobianRow>> {
        if *key == EquationKey::SaturatedGas {
            None
        } else {
            self.base.eval_jacobian_rows(key, conns, backend)
        }
    }
    fn dependents(&self, key: &EquationKey) -> Vec<(crate::connections::ConnId, Quantity)> {
        if *key == EquationKey::SaturatedGas {
            let mut v = Vec::new();
            if let Some(o1) = self.base.base.outl.first().copied() {
                v.push((o1, Quantity::Pressure));
                v.push((o1, Quantity::Enthalpy));
            }
            v
        } else {
            self.base.dependents(key)
        }
    }
    fn comp_vars(&self) -> Vec<CompVar> {
        self.base.comp_vars()
    }
    fn comp_var_value(&self, var: CompVar) -> f64 {
        self.base.comp_var_value(var)
    }
    fn set_comp_var(&mut self, var: CompVar, value: f64) {
        self.base.set_comp_var(var, value);
    }
}

/// A heat exchanger with parallel flow arrangement.
#[derive(Debug, Clone)]
pub struct ParallelFlowHeatExchanger {
    pub base: HeatExchanger,
}

impl ParallelFlowHeatExchanger {
    /// Create a parallel-flow heat exchanger.
    pub fn new(id: CompId, label: &str) -> Self {
        ParallelFlowHeatExchanger { base: HeatExchanger::new(id, label) }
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
    /// Set the hot-side effectiveness.
    pub fn set_eff_hot(&mut self, e: f64) {
        self.base.set_eff_hot(e);
    }
    /// Set the cold-side effectiveness.
    pub fn set_eff_cold(&mut self, e: f64) {
        self.base.set_eff_cold(e);
    }
}

impl Component for ParallelFlowHeatExchanger {
    fn base(&self) -> &ComponentBase {
        &self.base.base
    }
    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base.base
    }
    fn kind(&self) -> &str {
        "ParallelFlowHeatExchanger"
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
        // Parallel flow: the LMTD uses the parallel-flow terminal differences.
        if *key == EquationKey::UA {
            let i1 = self.base.base.inl.first()?;
            let i2 = self.base.base.inl.get(1)?;
            let o1 = self.base.base.outl.first()?;
            let o2 = self.base.base.outl.get(1)?;
            let t_i1 = conns[i1.0].temperature(backend)?;
            let t_i2 = conns[i2.0].temperature(backend)?;
            let t_o1 = conns[o1.0].temperature(backend)?;
            let t_o2 = conns[o2.0].temperature(backend)?;
            // Parallel flow: ΔT1 = T_in1 - T_in2, ΔT2 = T_out1 - T_out2.
            let lmtd = smoothed_lmtd(t_i1 - t_i2, t_o1 - t_o2);
            let q = conns[i1.0].base().m * (conns[o1.0].base().h - conns[i1.0].base().h);
            Some(q + self.base.ua * lmtd)
        } else {
            self.base.eval_residual(key, conns, backend)
        }
    }
    fn eval_residuals(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        backend: &dyn FluidBackend,
    ) -> Vec<f64> {
        if *key == EquationKey::UA {
            self.eval_residual(key, conns, backend).into_iter().collect()
        } else {
            self.base.eval_residuals(key, conns, backend)
        }
    }
    fn eval_jacobian_row(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        backend: &dyn FluidBackend,
    ) -> Option<super::base::AnalyticJacobianRow> {
        if *key == EquationKey::UA {
            None
        } else {
            self.base.eval_jacobian_row(key, conns, backend)
        }
    }
    fn eval_jacobian_rows(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        backend: &dyn FluidBackend,
    ) -> Option<Vec<super::base::AnalyticJacobianRow>> {
        if *key == EquationKey::UA {
            None
        } else {
            self.base.eval_jacobian_rows(key, conns, backend)
        }
    }
    fn dependents(&self, key: &EquationKey) -> Vec<(crate::connections::ConnId, Quantity)> {
        self.base.dependents(key)
    }
    fn comp_vars(&self) -> Vec<CompVar> {
        self.base.comp_vars()
    }
    fn comp_var_value(&self, var: CompVar) -> f64 {
        self.base.comp_var_value(var)
    }
    fn set_comp_var(&mut self, var: CompVar, value: f64) {
        self.base.set_comp_var(var, value);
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

    fn hx() -> HeatExchanger {
        let mut hx = HeatExchanger::new(CompId(0), "hx");
        hx.base.inl.push(ConnId(0));
        hx.base.inl.push(ConnId(1));
        hx.base.outl.push(ConnId(2));
        hx.base.outl.push(ConnId(3));
        hx
    }

    #[test]
    fn smoothed_lmtd_standard_region() {
        // Both differences well above eps -> standard LMTD.
        let v = smoothed_lmtd(10.0, 5.0);
        let expected = (10.0 - 5.0) / (10.0_f64.ln() - 5.0_f64.ln());
        assert!((v - expected).abs() < 1e-9);
    }

    #[test]
    fn smoothed_lmtd_equal_differences() {
        let v = smoothed_lmtd(8.0, 8.0);
        assert!((v - 8.0).abs() < 1e-9);
    }

    #[test]
    fn energy_balance_constraints_residual() {
        let hx = hx();
        let conns = vec![conn(0, 1.0, 1e5, 84006.0), conn(1, 2.0, 1e5, 400e3), conn(2, 1.0, 1e5, 83006.0), conn(3, 2.0, 1e5, 410e3)];
        let b = MockFluidBackend::new();
        // 1*(83006-84006) + 2*(410000-400000) = -1000 + 20000 = 19000
        let r = hx.eval_residual(&EquationKey::EnergyBalanceConstraints, &conns, &b).unwrap();
        assert!((r - 19000.0).abs() < 1e-6);
    }

    #[test]
    fn ua_residual_form() {
        let mut hx = hx();
        hx.set_ua(1000.0);
        let conns = vec![conn(0, 1.0, 1e5, 84006.0), conn(1, 2.0, 1e5, 400e3), conn(2, 1.0, 1e5, 83006.0), conn(3, 2.0, 1e5, 410e3)];
        let b = MockFluidBackend::new();
        let r = hx.eval_residual(&EquationKey::UA, &conns, &b);
        assert!(r.is_some());
    }
}
