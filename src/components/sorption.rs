//! Sorption cycle components (`Absorber`, `Desorber`) matching TESPy v0.12.
//!
//! - [`Absorber`]: absorbs refrigerant vapor (`in1`) into a strong/concentrated
//!   absorbent solution (`in2`), rejecting heat `q` and producing a weak/diluted
//!   solution (`out1`).
//! - [`Desorber`]: generator of an absorption chiller/heat pump. Supplies heat
//!   `q` to a weak/diluted solution (`in1`), separating refrigerant vapor
//!   (`out1`) and a strong/concentrated solution (`out2`).
//!
//! In both components, the first fluid mass fraction on each solution stream
//! is used as the absorbent mass fraction (e.g. `LiBr` in a `LiBr–H2O` pair).

use super::base::{CompId, CompVar, Component, ComponentBase, EquationKey};
use crate::connections::{ConnId, Connection};
use crate::fluid::FluidBackend;
use crate::units::Quantity;

/// Extract the absorbent concentration (first fluid mass fraction), if any.
fn absorbent_fraction(conn: &Connection) -> Option<f64> {
    conn.base().fluid.get(0)
}

/// Absorber component (`in1` vapor, `in2` strong solution → `out1` weak solution).
#[derive(Debug, Clone)]
pub struct Absorber {
    /// Common component bookkeeping.
    pub base: ComponentBase,
    /// Heat rejected (W, [`CompVar::Heat`]; negative for heat leaving the absorber).
    pub q: f64,
    /// Optional target weak-solution absorbent mass fraction.
    pub xi_weak: Option<f64>,
    /// Optional absorber pressure (Pa).
    pub p_abs: Option<f64>,
}

impl Absorber {
    /// Create a new [`Absorber`] with default parameters (`q` unsolved/`NaN`).
    pub fn new(id: CompId, label: &str) -> Self {
        Absorber {
            base: ComponentBase::new(id, label),
            q: f64::NAN,
            xi_weak: None,
            p_abs: None,
        }
    }

    /// Set the absorbed/rejected heat transfer rate `q` (W).
    pub fn set_q(&mut self, q: f64) {
        self.q = q;
        self.base.heat = Some(q);
    }
}

impl Component for Absorber {
    fn base(&self) -> &ComponentBase {
        &self.base
    }

    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base
    }

    fn kind(&self) -> &str {
        "Absorber"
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
            EquationKey::FluidBalance,
            EquationKey::EnergyBalance,
            EquationKey::PressureEquality,
        ]
    }

    fn eval_residual(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        _backend: &dyn FluidBackend,
    ) -> Option<f64> {
        if self.base.inl.len() < 2 || self.base.outl.is_empty() {
            return None;
        }
        let in1 = conns[self.base.inl[0].0].base();
        let in2 = conns[self.base.inl[1].0].base();
        let out1 = conns[self.base.outl[0].0].base();

        match key {
            EquationKey::MassFlowEquality => Some(out1.m - (in1.m + in2.m)),
            EquationKey::FluidBalance => {
                let x_in2 = absorbent_fraction(&conns[self.base.inl[1].0])?;
                let x_out1 = absorbent_fraction(&conns[self.base.outl[0].0])?;
                Some(out1.m * x_out1 - in2.m * x_in2)
            }
            EquationKey::EnergyBalance => {
                let q = self.base.heat.unwrap_or(self.q);
                Some(q - (out1.m * out1.h - in1.m * in1.h - in2.m * in2.h))
            }
            EquationKey::PressureEquality => Some(out1.p - in2.p),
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
            EquationKey::FluidBalance => vec![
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
            EquationKey::PressureEquality => vec![
                (i2, Quantity::Pressure),
                (o1, Quantity::Pressure),
            ],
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

/// Desorber (generator) component (`in1` weak solution → `out1` vapor, `out2` strong solution).
#[derive(Debug, Clone)]
pub struct Desorber {
    /// Common component bookkeeping.
    pub base: ComponentBase,
    /// Heat input (W, [`CompVar::Heat`]; positive for heat entering the desorber).
    pub q: f64,
}

impl Desorber {
    /// Create a new [`Desorber`] with default parameters (`q` unsolved/`NaN`).
    pub fn new(id: CompId, label: &str) -> Self {
        Desorber {
            base: ComponentBase::new(id, label),
            q: f64::NAN,
        }
    }

    /// Set the heat input `q` (W).
    pub fn set_q(&mut self, q: f64) {
        self.q = q;
        self.base.heat = Some(q);
    }
}

impl Component for Desorber {
    fn base(&self) -> &ComponentBase {
        &self.base
    }

    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base
    }

    fn kind(&self) -> &str {
        "Desorber"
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
            EquationKey::FluidBalance,
            EquationKey::EnergyBalance,
            EquationKey::PressureEquality,
        ]
    }

    fn eval_residual(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        _backend: &dyn FluidBackend,
    ) -> Option<f64> {
        if self.base.inl.is_empty() || self.base.outl.len() < 2 {
            return None;
        }
        let in1 = conns[self.base.inl[0].0].base();
        let out1 = conns[self.base.outl[0].0].base();
        let out2 = conns[self.base.outl[1].0].base();

        match key {
            EquationKey::MassFlowEquality => Some((out1.m + out2.m) - in1.m),
            EquationKey::FluidBalance => {
                let x_in1 = absorbent_fraction(&conns[self.base.inl[0].0])?;
                let x_out2 = absorbent_fraction(&conns[self.base.outl[1].0])?;
                Some(out2.m * x_out2 - in1.m * x_in1)
            }
            EquationKey::EnergyBalance => {
                let q = self.base.heat.unwrap_or(self.q);
                Some(q - (out1.m * out1.h + out2.m * out2.h - in1.m * in1.h))
            }
            EquationKey::PressureEquality => Some(out1.p - out2.p),
            _ => None,
        }
    }

    fn dependents(&self, key: &EquationKey) -> Vec<(ConnId, Quantity)> {
        if self.base.inl.is_empty() || self.base.outl.len() < 2 {
            return Vec::new();
        }
        let i1 = self.base.inl[0];
        let o1 = self.base.outl[0];
        let o2 = self.base.outl[1];

        match key {
            EquationKey::MassFlowEquality => vec![
                (i1, Quantity::MassFlow),
                (o1, Quantity::MassFlow),
                (o2, Quantity::MassFlow),
            ],
            EquationKey::FluidBalance => vec![
                (i1, Quantity::MassFlow),
                (o2, Quantity::MassFlow),
            ],
            EquationKey::EnergyBalance => vec![
                (i1, Quantity::MassFlow),
                (i1, Quantity::Enthalpy),
                (o1, Quantity::MassFlow),
                (o1, Quantity::Enthalpy),
                (o2, Quantity::MassFlow),
                (o2, Quantity::Enthalpy),
            ],
            EquationKey::PressureEquality => vec![
                (o1, Quantity::Pressure),
                (o2, Quantity::Pressure),
            ],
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::connections::ConnectionBase;
    use crate::data::FluidComposition;
    use crate::fluid::MockFluidBackend;

    #[allow(clippy::too_many_arguments)]
    fn make_conn(
        id: usize,
        label: &str,
        src: CompId,
        src_port: &str,
        dst: CompId,
        dst_port: &str,
        m: f64,
        p: f64,
        h: f64,
        x_libr: f64,
    ) -> Connection {
        let mut c = Connection::new(ConnectionBase::new(
            ConnId(id),
            label,
            (src, src_port.into()),
            (dst, dst_port.into()),
        ));
        c.set_m(m);
        c.set_p(p);
        c.set_h(h);
        c.base_mut().fluid = FluidComposition::from_map(&[
            ("LiBr".into(), x_libr),
            ("water".into(), 1.0 - x_libr),
        ]);
        c
    }

    #[test]
    fn absorber_balanced_libr_h2o_residuals_are_zero() {
        let backend = MockFluidBackend::new();
        let mut abs = Absorber::new(CompId(2), "absorber");
        abs.base.inl = vec![ConnId(0), ConnId(1)];
        abs.base.outl = vec![ConnId(2)];
        abs.p_abs = Some(1_000.0);
        abs.xi_weak = Some(0.54);
        abs.set_comp_var(CompVar::Heat, -137_200.0);

        let conns = vec![
            // in1: refrigerant vapor (pure H2O)
            make_conn(0, "vapor_in", CompId(0), "out1", CompId(2), "in1", 0.05, 1_000.0, 2_514_000.0, 0.0),
            // in2: strong LiBr solution (60% LiBr)
            make_conn(1, "strong_in", CompId(1), "out1", CompId(2), "in2", 0.45, 1_000.0, 120_000.0, 0.60),
            // out1: weak LiBr solution (54% LiBr)
            make_conn(2, "weak_out", CompId(2), "out1", CompId(3), "in1", 0.50, 1_000.0, 85_000.0, 0.54),
        ];

        assert_eq!(abs.kind(), "Absorber");
        assert_eq!(abs.comp_vars(), vec![CompVar::Heat]);
        assert_eq!(abs.comp_var_value(CompVar::Heat), -137_200.0);

        for key in abs.equation_keys() {
            let r = abs.eval_residual(&key, &conns, &backend).unwrap();
            assert!(r.abs() < 1e-9, "Absorber residual {:?} = {}", key, r);
        }
    }

    #[test]
    fn desorber_balanced_libr_h2o_residuals_are_zero() {
        let backend = MockFluidBackend::new();
        let mut des = Desorber::new(CompId(2), "desorber");
        des.base.inl = vec![ConnId(0)];
        des.base.outl = vec![ConnId(1), ConnId(2)];
        des.set_comp_var(CompVar::Heat, 147_000.0);

        let conns = vec![
            // in1: weak LiBr solution (54% LiBr)
            make_conn(0, "weak_in", CompId(0), "out1", CompId(2), "in1", 0.50, 10_000.0, 160_000.0, 0.54),
            // out1: refrigerant vapor (pure H2O)
            make_conn(1, "vapor_out", CompId(2), "out1", CompId(3), "in1", 0.05, 10_000.0, 2_650_000.0, 0.0),
            // out2: strong LiBr solution (60% LiBr)
            make_conn(2, "strong_out", CompId(2), "out2", CompId(4), "in1", 0.45, 10_000.0, 210_000.0, 0.60),
        ];

        assert_eq!(des.kind(), "Desorber");
        assert_eq!(des.comp_vars(), vec![CompVar::Heat]);
        assert_eq!(des.comp_var_value(CompVar::Heat), 147_000.0);

        for key in des.equation_keys() {
            let r = des.eval_residual(&key, &conns, &backend).unwrap();
            assert!(r.abs() < 1e-9, "Desorber residual {:?} = {}", key, r);
        }
    }
}
