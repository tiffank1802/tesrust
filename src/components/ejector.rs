//! Ejector component with selectable thermodynamic models:
//!
//! 1. [`EjectorModelKind::HemConstantPressure`] — 1D Homogeneous Equilibrium
//!    Model (constant-pressure mixing, equations E1–E12).
//! 2. [`EjectorModelKind::Elbel0D`] — 0D empirical efficiency correlation
//!    (Elbel & Hrnjak 2008) in product form:
//!    `eta * (h_m - h(p_d, s_m)) - w * (h(p_d, s_s) - h_s) = 0`.
//! 3. [`EjectorModelKind::KeenanHuang1D`] — 1D gas-dynamic constant-pressure
//!    mixing model with normal shock and diffuser recovery (Keenan 1950 /
//!    Huang et al. 1999).
//!
//! Ports:
//! - `in1`: primary (motive) inlet
//! - `in2`: secondary (suction) inlet
//! - `out1`: mixed discharge outlet

use super::base::{CompId, Component, ComponentBase, EquationKey};
use crate::connections::{ConnId, Connection};
use crate::data::SimpleDataContainer;
use crate::error::{Result, TESPyError};
use crate::fluid::{FluidBackend, MixingRule};
use crate::units::Quantity;

/// Computed 1D/0D operating point of an ejector.
#[derive(Debug, Clone)]
pub struct EjectorPoint {
    /// Entrainment ratio `w = m_suction / m_motive`.
    pub w: f64,
    /// Predicted discharge pressure (Pa).
    pub p_out: f64,
    /// Discharge specific enthalpy (J/kg).
    pub h_out: f64,
    /// Motive nozzle exit velocity (m/s), if applicable.
    pub u_motive: Option<f64>,
    /// Mixed stream velocity before diffuser (m/s), if applicable.
    pub u_mix: Option<f64>,
    /// Second-law check: `(1 + w) * s_out >= s_m + w * s_s`.
    pub second_law_ok: bool,
}

/// Selectable ejector thermodynamic model.
#[derive(Debug, Clone)]
pub enum EjectorModelKind {
    /// 1D Homogeneous Equilibrium Model with constant-pressure mixing (E1–E12).
    HemConstantPressure {
        eta_nozzle: f64,
        eta_mix: f64,
        eta_diffuser: f64,
    },
    /// 0D Elbel & Hrnjak (2008) efficiency correlation.
    Elbel0D {
        eta: f64,
    },
    /// 1D Keenan (1950) / Huang (1999) constant-pressure mixing + normal shock.
    KeenanHuang1D {
        eta_nozzle: f64,
        phi_mix: f64,
        eta_diffuser: f64,
        /// Specific heat ratio `gamma = cp / cv` (e.g. 1.33 for steam, 1.12 for R134a).
        gamma: f64,
    },
}

impl EjectorModelKind {
    /// Stable model identifier.
    pub fn id(&self) -> &'static str {
        match self {
            Self::HemConstantPressure { .. } => "hem_constant_pressure",
            Self::Elbel0D { .. } => "elbel_0d",
            Self::KeenanHuang1D { .. } => "keenan_huang_1d",
        }
    }

    /// Evaluate the ejector model residual for `(p_m, h_m)`, `(p_s, h_s)`,
    /// `(p_out, h_out)` and entrainment ratio `w = m_s / m_m`.
    #[allow(clippy::too_many_arguments)]
    pub fn eval_pressure_residual(
        &self,
        backend: &dyn FluidBackend,
        fluid: &str,
        p_m: f64,
        h_m: f64,
        p_s: f64,
        h_s: f64,
        p_out: f64,
        w: f64,
    ) -> Result<f64> {
        match *self {
            Self::Elbel0D { eta } => {
                // Product form: eta * (h_m - h(p_d, s_m)) - w * (h(p_d, s_s) - h_s) = 0
                let rule = MixingRule::IDEAL_COND;
                let h_m_pd = backend.isentropic(fluid, p_m, h_m, p_out, rule)?;
                let h_s_pd = backend.isentropic(fluid, p_s, h_s, p_out, rule)?;
                Ok(eta * (h_m - h_m_pd) - w * (h_s_pd - h_s))
            }
            Self::HemConstantPressure { .. } | Self::KeenanHuang1D { .. } => {
                let pt = self.evaluate_point(backend, fluid, p_m, h_m, p_s, h_s, w)?;
                Ok(p_out - pt.p_out)
            }
        }
    }

    /// Compute the operating point (`p_out`, `h_out`, internal velocities,
    /// second-law check) for a given entrainment ratio `w`.
    #[allow(clippy::too_many_arguments)]
    pub fn evaluate_point(
        &self,
        backend: &dyn FluidBackend,
        fluid: &str,
        p_m: f64,
        h_m: f64,
        p_s: f64,
        h_s: f64,
        w: f64,
    ) -> Result<EjectorPoint> {
        if !(p_m > p_s && p_s > 0.0 && w >= 0.0) {
            return Err(TESPyError::Component(format!(
                "ejector domain error: require p_m > p_s > 0 and w >= 0 (got p_m={p_m}, p_s={p_s}, w={w})"
            )));
        }
        let rule = MixingRule::IDEAL_COND;
        let h_out = (h_m + w * h_s) / (1.0 + w);

        match *self {
            Self::HemConstantPressure {
                eta_nozzle,
                eta_mix,
                eta_diffuser,
            } => {
                // (E1)-(E3): motive nozzle expansion to p_s
                let h_1s = backend.isentropic(fluid, p_m, h_m, p_s, rule)?;
                let dh_noz = (h_m - h_1s).max(0.0);
                let h_1 = h_m - eta_nozzle * dh_noz;
                // (E4): motive exit velocity
                let u_m = (2.0 * (h_m - h_1).max(0.0)).sqrt();
                // (E6): constant-pressure mixing velocity
                let u_mix = eta_mix * u_m / (1.0 + w);
                // (E7)-(E8): mixed static enthalpy
                let h_mix = h_out - 0.5 * u_mix * u_mix;
                // (E9): mixed entropy at p_s
                let s_mix = backend.s_ph(fluid, p_s, h_mix)?;
                // (E10): diffuser isentropic target enthalpy
                let h_out_s = h_mix + eta_diffuser * (h_out - h_mix);

                // (E11): root-find p_out in [p_s, p_m] such that s(p_out, h_out_s) == s_mix
                // s(p, h) decreases with p at fixed h.
                let mut lo = p_s.ln();
                let mut hi = p_m.ln();
                for _ in 0..80 {
                    let mid = 0.5 * (lo + hi);
                    let p_mid = mid.exp();
                    let s_mid = backend.s_ph(fluid, p_mid, h_out_s)?;
                    if s_mid > s_mix {
                        lo = mid;
                    } else {
                        hi = mid;
                    }
                    if (hi - lo).abs() < 1e-12 {
                        break;
                    }
                }
                let p_out = (0.5 * (lo + hi)).exp();
                let second_law_ok = check_second_law(backend, fluid, p_m, h_m, p_s, h_s, p_out, h_out, w);
                Ok(EjectorPoint {
                    w,
                    p_out,
                    h_out,
                    u_motive: Some(u_m),
                    u_mix: Some(u_mix),
                    second_law_ok,
                })
            }
            Self::Elbel0D { eta } => {
                // Solve eta * (h_m - h(p_d, s_m)) - w * (h(p_d, s_s) - h_s) = 0 in [p_s, p_m]
                let mut lo = p_s.ln();
                let mut hi = p_m.ln();
                for _ in 0..80 {
                    let mid = 0.5 * (lo + hi);
                    let p_mid = mid.exp();
                    let h_m_pd = backend.isentropic(fluid, p_m, h_m, p_mid, rule)?;
                    let h_s_pd = backend.isentropic(fluid, p_s, h_s, p_mid, rule)?;
                    let f = eta * (h_m - h_m_pd) - w * (h_s_pd - h_s);
                    // At p_s: f > 0; at p_m: f <= 0.
                    if f > 0.0 {
                        lo = mid;
                    } else {
                        hi = mid;
                    }
                    if (hi - lo).abs() < 1e-12 {
                        break;
                    }
                }
                let p_out = (0.5 * (lo + hi)).exp();
                let second_law_ok = check_second_law(backend, fluid, p_m, h_m, p_s, h_s, p_out, h_out, w);
                Ok(EjectorPoint {
                    w,
                    p_out,
                    h_out,
                    u_motive: None,
                    u_mix: None,
                    second_law_ok,
                })
            }
            Self::KeenanHuang1D {
                eta_nozzle,
                phi_mix,
                eta_diffuser,
                gamma,
            } => {
                // 1D gas-dynamic model (Keenan 1950 / Huang et al. 1999):
                // 1. Primary expansion to p_s
                let h_1s = backend.isentropic(fluid, p_m, h_m, p_s, rule)?;
                let dh_noz = (h_m - h_1s).max(0.0);
                let u_1y = (2.0 * eta_nozzle * dh_noz).sqrt();

                // Estimate speed of sound from ideal-gas relation a = sqrt(gamma * R * T)
                let t_mix_est = backend.t_ph(fluid, p_s, h_out).map(|b| b.t).unwrap_or(300.0);
                let mm = backend.molar_mass(fluid).max(1.0); // g/mol
                let r_spec = 8314.462618 / mm; // J/(kg·K)
                let a_mix = (gamma * r_spec * t_mix_est).sqrt().max(1.0);

                // 2. Constant-pressure mixing
                let u_mix = phi_mix * u_1y / (1.0 + w);
                let m_3 = u_mix / a_mix;

                // 3. Normal shock (if supersonic M_3 > 1)
                let (p_4, m_4) = if m_3 > 1.0 {
                    let m3_sq = m_3 * m_3;
                    let p_ratio = 1.0 + (2.0 * gamma / (gamma + 1.0)) * (m3_sq - 1.0);
                    let m4_sq = (1.0 + 0.5 * (gamma - 1.0) * m3_sq)
                        / (gamma * m3_sq - 0.5 * (gamma - 1.0));
                    (p_s * p_ratio, m4_sq.max(0.0).sqrt())
                } else {
                    (p_s, m_3)
                };

                // 4. Subsonic diffuser recovery to stagnation
                let recovery =
                    (1.0 + eta_diffuser * 0.5 * (gamma - 1.0) * m_4 * m_4).powf(gamma / (gamma - 1.0));
                let p_out = (p_4 * recovery).clamp(p_s, p_m);
                let second_law_ok = check_second_law(backend, fluid, p_m, h_m, p_s, h_s, p_out, h_out, w);
                Ok(EjectorPoint {
                    w,
                    p_out,
                    h_out,
                    u_motive: Some(u_1y),
                    u_mix: Some(u_mix),
                    second_law_ok,
                })
            }
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn check_second_law(
    backend: &dyn FluidBackend,
    fluid: &str,
    p_m: f64,
    h_m: f64,
    p_s: f64,
    h_s: f64,
    p_out: f64,
    h_out: f64,
    w: f64,
) -> bool {
    let Ok(s_m) = backend.s_ph(fluid, p_m, h_m) else {
        return false;
    };
    let Ok(s_s) = backend.s_ph(fluid, p_s, h_s) else {
        return false;
    };
    let Ok(s_out) = backend.s_ph(fluid, p_out, h_out) else {
        return false;
    };
    let lhs = (1.0 + w) * s_out;
    let rhs = s_m + w * s_s;
    lhs + 1e-9 * rhs.abs().max(1.0) >= rhs
}

/// Ejector component (`in1` motive, `in2` suction → `out1` discharge).
#[derive(Debug, Clone)]
pub struct Ejector {
    pub base: ComponentBase,
    pub model: EjectorModelKind,
}

impl Ejector {
    /// Create an ejector with the chosen thermodynamic model.
    pub fn new(id: CompId, label: &str, model: EjectorModelKind) -> Self {
        let mut base = ComponentBase::new(id, label);
        base.params.set(
            "w",
            SimpleDataContainer::with_value(f64::NAN, f64::NAN, None),
        );
        Ejector { base, model }
    }

    /// Convenience constructor for the default HEM 1D constant-pressure model.
    pub fn hem(id: CompId, label: &str, eta_nozzle: f64, eta_mix: f64, eta_diffuser: f64) -> Self {
        Self::new(
            id,
            label,
            EjectorModelKind::HemConstantPressure {
                eta_nozzle,
                eta_mix,
                eta_diffuser,
            },
        )
    }

    /// Convenience constructor for the 0D Elbel empirical model.
    pub fn elbel(id: CompId, label: &str, eta: f64) -> Self {
        Self::new(id, label, EjectorModelKind::Elbel0D { eta })
    }

    /// Convenience constructor for the 1D Keenan/Huang gas-dynamic model.
    pub fn keenan_huang(
        id: CompId,
        label: &str,
        eta_nozzle: f64,
        phi_mix: f64,
        eta_diffuser: f64,
        gamma: f64,
    ) -> Self {
        Self::new(
            id,
            label,
            EjectorModelKind::KeenanHuang1D {
                eta_nozzle,
                phi_mix,
                eta_diffuser,
                gamma,
            },
        )
    }

    /// Evaluate the internal operating point at the current connection states.
    pub fn operating_point(
        &self,
        conns: &[Connection],
        backend: &dyn FluidBackend,
    ) -> Result<EjectorPoint> {
        if self.base.inl.len() < 2 || self.base.outl.is_empty() {
            return Err(TESPyError::Component("Ejector requires in1, in2, out1".into()));
        }
        let m_c = &conns[self.base.inl[0].0];
        let s_c = &conns[self.base.inl[1].0];
        let fluid = m_c
            .base()
            .fluid
            .fluids
            .first()
            .ok_or_else(|| TESPyError::Component("Ejector motive fluid missing".into()))?;
        let w = s_c.base().m / m_c.base().m;
        self.model.evaluate_point(
            backend,
            fluid,
            m_c.base().p,
            m_c.base().h,
            s_c.base().p,
            s_c.base().h,
            w,
        )
    }
}

impl Component for Ejector {
    fn base(&self) -> &ComponentBase {
        &self.base
    }
    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base
    }
    fn kind(&self) -> &str {
        "Ejector"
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
            EquationKey::EjectorModel,
        ]
    }

    fn eval_residual(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        backend: &dyn FluidBackend,
    ) -> Option<f64> {
        if self.base.inl.len() < 2 || self.base.outl.is_empty() {
            return None;
        }
        let m_c = &conns[self.base.inl[0].0];
        let s_c = &conns[self.base.inl[1].0];
        let o_c = &conns[self.base.outl[0].0];

        match key {
            EquationKey::MassFlowEquality => Some(o_c.base().m - (m_c.base().m + s_c.base().m)),
            EquationKey::EnergyBalance => Some(
                o_c.base().m * o_c.base().h
                    - (m_c.base().m * m_c.base().h + s_c.base().m * s_c.base().h),
            ),
            EquationKey::EjectorModel => {
                if m_c.base().m <= 0.0 || s_c.base().m < 0.0 {
                    return None;
                }
                let fluid = m_c.base().fluid.fluids.first()?;
                let w = s_c.base().m / m_c.base().m;
                self.model
                    .eval_pressure_residual(
                        backend,
                        fluid,
                        m_c.base().p,
                        m_c.base().h,
                        s_c.base().p,
                        s_c.base().h,
                        o_c.base().p,
                        w,
                    )
                    .ok()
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
        if self.base.inl.len() < 2 || self.base.outl.is_empty() {
            return None;
        }
        let i1 = self.base.inl[0];
        let i2 = self.base.inl[1];
        let o1 = self.base.outl[0];
        let c1 = conns[i1.0].base();
        let c2 = conns[i2.0].base();
        let co = conns[o1.0].base();
        match key {
            EquationKey::MassFlowEquality => Some((
                vec![
                    (i1, Quantity::MassFlow, -1.0),
                    (i2, Quantity::MassFlow, -1.0),
                    (o1, Quantity::MassFlow, 1.0),
                ],
                None,
            )),
            EquationKey::EnergyBalance => Some((
                vec![
                    (i1, Quantity::MassFlow, -c1.h),
                    (i1, Quantity::Enthalpy, -c1.m),
                    (i2, Quantity::MassFlow, -c2.h),
                    (i2, Quantity::Enthalpy, -c2.m),
                    (o1, Quantity::MassFlow, co.h),
                    (o1, Quantity::Enthalpy, co.m),
                ],
                None,
            )),
            _ => None,
        }
    }

    fn dependents(&self, key: &EquationKey) -> Vec<(ConnId, Quantity)> {
        if self.base.inl.len() < 2 || self.base.outl.is_empty() {
            return Vec::new();
        }
        let i1 = self.base.inl[0];
        let i2 = self.base.inl[1];
        let o1 = self.base.outl[0];
        match key {
            EquationKey::MassFlowEquality => vec![
                (i1, Quantity::MassFlow),
                (i2, Quantity::MassFlow),
                (o1, Quantity::MassFlow),
            ],
            EquationKey::EnergyBalance => vec![
                (i1, Quantity::MassFlow),
                (i1, Quantity::Enthalpy),
                (i2, Quantity::MassFlow),
                (i2, Quantity::Enthalpy),
                (o1, Quantity::MassFlow),
                (o1, Quantity::Enthalpy),
            ],
            EquationKey::EjectorModel => vec![
                (i1, Quantity::MassFlow),
                (i1, Quantity::Pressure),
                (i1, Quantity::Enthalpy),
                (i2, Quantity::MassFlow),
                (i2, Quantity::Pressure),
                (i2, Quantity::Enthalpy),
                (o1, Quantity::Pressure),
            ],
            _ => Vec::new(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::connections::ConnectionBase;
    use crate::data::FluidComposition;
    use crate::fluid::MockFluidBackend;

    fn make_ejector_conns(p_m: f64, h_m: f64, p_s: f64, h_s: f64, w: f64) -> Vec<Connection> {
        let fl = FluidComposition::from_map(&[("water".into(), 1.0)]);
        let mut c_m = Connection::new(ConnectionBase::new(
            ConnId(0), "motive", (CompId(0), "out1".into()), (CompId(2), "in1".into()),
        ));
        c_m.set_m(1.0);
        c_m.set_p(p_m);
        c_m.set_h(h_m);
        c_m.base_mut().fluid = fl.clone();

        let mut c_s = Connection::new(ConnectionBase::new(
            ConnId(1), "suction", (CompId(1), "out1".into()), (CompId(2), "in2".into()),
        ));
        c_s.set_m(w);
        c_s.set_p(p_s);
        c_s.set_h(h_s);
        c_s.base_mut().fluid = fl.clone();

        let mut c_o = Connection::new(ConnectionBase::new(
            ConnId(2), "out", (CompId(2), "out1".into()), (CompId(3), "in1".into()),
        ));
        c_o.set_m(1.0 + w);
        c_o.set_p(0.5 * (p_m + p_s));
        c_o.set_h((h_m + w * h_s) / (1.0 + w));
        c_o.base_mut().fluid = fl;

        vec![c_m, c_s, c_o]
    }

    #[test]
    fn all_three_ejector_models_produce_valid_pressure_lift() {
        let backend = MockFluidBackend::new();
        let p_m = 500_000.0;
        let h_m = 2_800_000.0;
        let p_s = 100_000.0;
        let h_s = 2_600_000.0;
        let w = 0.5;

        for mut ej in [
            Ejector::hem(CompId(2), "ej_hem", 0.85, 0.85, 0.85),
            Ejector::elbel(CompId(2), "ej_elbel", 0.25),
            Ejector::keenan_huang(CompId(2), "ej_kh", 0.85, 0.85, 0.85, 1.33),
        ] {
            ej.base.inl = vec![ConnId(0), ConnId(1)];
            ej.base.outl = vec![ConnId(2)];
            let mut conns = make_ejector_conns(p_m, h_m, p_s, h_s, w);
            let pt = ej.operating_point(&conns, &backend).unwrap();
            assert!(
                pt.p_out > p_s && pt.p_out < p_m,
                "{}: expected p_s < p_out < p_m, got {}",
                ej.model.id(),
                pt.p_out
            );
            assert!((pt.h_out - (h_m + w * h_s) / (1.0 + w)).abs() < 1e-6);

            // At the solved p_out, all residuals must be ~0.
            conns[2].base_mut().p = pt.p_out;
            assert_eq!(ej.eval_residual(&EquationKey::MassFlowEquality, &conns, &backend), Some(0.0));
            assert!(ej.eval_residual(&EquationKey::EnergyBalance, &conns, &backend).unwrap().abs() < 1e-6);
            assert!(ej.eval_residual(&EquationKey::EjectorModel, &conns, &backend).unwrap().abs() < 1e-3);
        }
    }
}
