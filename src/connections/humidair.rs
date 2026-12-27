//! The humid-air connection (`HAConnection`).
//!
//! Mirrors `tespy.connections.humidairconnection.HAConnection`. A humid-air
//! connection carries the air mass flow `m`, pressure `p`, enthalpy `h`,
//! humidity ratio `w`, the dry-air / water mass flows `mHA` / `mH2O`, and the
//! derived relative-humidity-related ratio `r`. Its thermodynamic state is
//! backed by the `humidair` mixing rule and resolved through
//! `HAPropsSI` (CoolProp's humid-air property library).

use super::base::{Connection, ConnectionBase, ConnId};
use crate::components::CompId;
use crate::fluid::FluidBackend;
use crate::units::Quantity;

/// A humid-air connection.
///
/// The primary unknowns are the same as a regular [`ConnectionBase`]
/// (`m`, `p`, `h`), plus the humidity ratio `w` and the derived air/water
/// mass flows and ratio `r`.
#[derive(Debug, Clone, PartialEq)]
pub struct HAConnection {
    pub base: ConnectionBase,
    /// Humidity ratio `w` (kg water / kg dry air).
    pub w: f64,
    /// Dry-air mass flow `mHA`, kg/s.
    pub mha: f64,
    /// Water mass flow `mH2O`, kg/s.
    pub mh2o: f64,
    /// Derived ratio `r`.
    pub r: f64,
}

impl HAConnection {
    /// Create a new humid-air connection (NaN unknowns).
    pub fn new(
        id: ConnId,
        label: &str,
        source: (CompId, String),
        target: (CompId, String),
    ) -> Self {
        HAConnection {
            base: ConnectionBase::new(id, label, source, target),
            w: f64::NAN,
            mha: f64::NAN,
            mh2o: f64::NAN,
            r: f64::NAN,
        }
    }

    /// Borrow the base.
    pub fn base(&self) -> &ConnectionBase {
        &self.base
    }
    /// Mutable borrow of the base.
    pub fn base_mut(&mut self) -> &mut ConnectionBase {
        &mut self.base
    }

    /// Set the humidity ratio specification.
    pub fn set_w(&mut self, w: f64) {
        self.w = w;
    }

    /// Resolve the derived air/water mass flows from the total mass flow and
    /// humidity ratio: `mH2O = m * w/(1+w)`, `mHA = m - mH2O`.
    pub fn resolve_mass_flows(&mut self) {
        if self.w.is_nan() || self.base.m.is_nan() {
            return;
        }
        let m_total = self.base.m;
        let mh2o = m_total * self.w / (1.0 + self.w);
        let mha = m_total - mh2o;
        self.mh2o = mh2o;
        self.mha = mha;
        self.r = if mha.abs() < 1e-30 { 0.0 } else { mh2o / mha };
    }

    /// The temperature (K) from `(p, h, w)` via `HAPropsSI`.
    pub fn temperature(&self, backend: &dyn FluidBackend) -> Option<f64> {
        if self.base.p.is_nan() || self.base.h.is_nan() || self.w.is_nan() {
            return None;
        }
        backend
            .ha_props_si("T", "P", self.base.p, "H", self.base.h, "W", self.w)
            .ok()
    }

    /// The specific humidity (mass fraction of water) from `(p, h, w)`.
    pub fn humidity_ratio(&self, backend: &dyn FluidBackend) -> Option<f64> {
        if self.base.p.is_nan() || self.base.h.is_nan() || self.w.is_nan() {
            return None;
        }
        backend
            .ha_props_si("W", "P", self.base.p, "H", self.base.h, "W", self.w)
            .ok()
    }

    /// The specific volume (m³/kg dry air) from `(p, h, w)` via `HAPropsSI`.
    pub fn specific_volume(&self, backend: &dyn FluidBackend) -> Option<f64> {
        if self.base.p.is_nan() || self.base.h.is_nan() || self.w.is_nan() {
            return None;
        }
        backend
            .ha_props_si("V", "P", self.base.p, "H", self.base.h, "W", self.w)
            .ok()
    }

    /// The relative humidity (0..1) from `(p, h, w)` via `HAPropsSI`.
    pub fn relative_humidity(&self, backend: &dyn FluidBackend) -> Option<f64> {
        if self.base.p.is_nan() || self.base.h.is_nan() || self.w.is_nan() {
            return None;
        }
        backend
            .ha_props_si("R", "P", self.base.p, "H", self.base.h, "W", self.w)
            .ok()
    }

    /// The display value of a quantity.
    pub fn display(&self, units: &crate::units::Units, q: Quantity) -> f64 {
        let si = match q {
            Quantity::MassFlow => self.base.m,
            Quantity::Pressure => self.base.p,
            Quantity::Enthalpy => self.base.h,
            _ => f64::NAN,
        };
        units.to_display(q, si)
    }

    /// Wrap the connection as a plain [`Connection`] for use in the solver.
    pub fn as_connection(&self) -> Connection {
        Connection::new(self.base.clone())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::components::CompId;

    #[test]
    fn resolve_mass_flows_from_humidity_ratio() {
        let mut ha = HAConnection::new(
            ConnId(0),
            "ha",
            (CompId(0), "out1".into()),
            (CompId(1), "in1".into()),
        );
        ha.base.m = 1.0;
        ha.set_w(0.01);
        ha.resolve_mass_flows();
        assert!((ha.mha - 1.0 / 1.01).abs() < 1e-9);
        assert!((ha.mh2o - 0.01 / 1.01).abs() < 1e-9);
        assert!((ha.r - 0.01).abs() < 1e-9);
    }

    #[test]
    fn display_reads_base() {
        let mut ha = HAConnection::new(
            ConnId(0),
            "ha",
            (CompId(0), "out1".into()),
            (CompId(1), "in1".into()),
        );
        ha.base.m = 2.0;
        ha.base.p = 1e5;
        ha.base.h = 300e3;
        let units = crate::units::Units::default();
        assert_eq!(ha.display(&units, Quantity::MassFlow), 2.0);
    }
}
