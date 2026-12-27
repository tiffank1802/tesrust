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
    /// Whether `w` was explicitly specified by the user.
    pub spec_w: bool,
    /// Dry-air mass flow `mHA`, kg/s.
    pub mha: f64,
    /// Water mass flow `mH2O`, kg/s.
    pub mh2o: f64,
    /// Relative humidity `r` (0..1) or derived mass ratio.
    pub r: f64,
    /// Specified relative humidity `r_spec` (0..1) when `spec_r` is true.
    pub r_spec: f64,
    /// Whether relative humidity was explicitly specified by the user.
    pub spec_r: bool,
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
            spec_w: false,
            mha: f64::NAN,
            mh2o: f64::NAN,
            r: f64::NAN,
            r_spec: f64::NAN,
            spec_r: false,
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

    /// Set total mass flow (kg/s).
    pub fn set_m(&mut self, m: f64) {
        self.base.m = m;
        self.base.spec.m = true;
    }

    /// Set pressure (Pa).
    pub fn set_p(&mut self, p: f64) {
        self.base.p = p;
        self.base.spec.p = true;
    }

    /// Set enthalpy (J/kg dry air).
    pub fn set_h(&mut self, h: f64) {
        self.base.h = h;
        self.base.spec.h = true;
    }

    /// Set temperature specification (K).
    pub fn set_t(&mut self, t: f64) {
        self.base.t_spec = t;
        self.base.spec.t = true;
    }

    /// Set the humidity ratio specification (kg H2O / kg dry air).
    pub fn set_w(&mut self, w: f64) {
        self.w = w;
        self.spec_w = true;
    }

    /// Set the relative humidity specification (`0.0..=1.0`).
    pub fn set_r(&mut self, r: f64) {
        self.r_spec = r;
        self.spec_r = true;
    }

    /// Resolve psychrometric state (`w`, `h`, `T`, `r`, `mHA`, `mH2O`) using `HAPropsSI`.
    pub fn resolve_from_backend(&mut self, backend: &dyn FluidBackend) {
        let p = self.base.p;
        if !p.is_finite() {
            return;
        }
        // 1. Resolve `w` from `(p, T, R)` if `r_spec` and `t_spec` are given.
        if self.w.is_nan() && self.spec_r && self.base.spec.t && self.base.t_spec.is_finite() {
            if let Ok(w) = backend.ha_props_si("W", "P", p, "T", self.base.t_spec, "R", self.r_spec)
            {
                if w.is_finite() {
                    self.w = w;
                }
            }
        }
        // 2. Resolve `h` from `(p, T, W)` if `t_spec` and `w` are known.
        if self.base.h.is_nan() && self.base.spec.t && self.base.t_spec.is_finite() && self.w.is_finite() {
            if let Ok(h) = backend.ha_props_si("H", "P", p, "T", self.base.t_spec, "W", self.w) {
                if h.is_finite() {
                    self.base.h = h;
                    self.base.spec.h = true;
                }
            }
        }
        // 3. Populate derived `T`, `r`, `mHA`, `mH2O`.
        if self.base.h.is_finite() && self.w.is_finite() {
            if let Ok(t) = backend.ha_props_si("T", "P", p, "H", self.base.h, "W", self.w) {
                self.base.t = t;
            }
            if let Ok(v) = backend.ha_props_si("V", "P", p, "H", self.base.h, "W", self.w) {
                self.base.v = v;
            }
            if let Ok(rh) = backend.ha_props_si("R", "P", p, "H", self.base.h, "W", self.w) {
                self.r = rh;
            }
        }
        if self.base.m.is_finite() && self.w.is_finite() {
            let mh2o = self.base.m * self.w / (1.0 + self.w);
            self.mh2o = mh2o;
            self.mha = self.base.m - mh2o;
        }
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
