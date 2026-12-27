//! Power and heat connections.
//!
//! Mirrors TESPy's `PowerConnection` and `HeatConnection`. A power connection
//! carries an energy flow `E` (W) between a component's power-outlet and
//! another component's power-inlet (or heat-inlet/outlet). The energy flow is
//! the primary unknown: it is either set by the user or solved as a variable,
//! exactly like a connection's `m`/`p`/`h`.
//!
//! TESPy derives `HeatConnection` from `PowerConnection`; in Rust both share
//! the same data layout via [`PowerConnCore`] and are distinguished at the
//! type level for port-graph validation (a heat connector only links to
//! heat/power ports, not fluid ports).

use super::base::{ConnId, ConnectionBase};
use crate::components::CompId;

/// The shared data layout of a power/heat connection.
#[derive(Debug, Clone, PartialEq)]
pub struct PowerConnCore {
    /// Energy flow, W.
    pub e: f64,
    /// Whether `E` has been specified (given) by the user.
    pub spec_e: bool,
}

impl PowerConnCore {
    /// Create an unsolved power/heat connection core.
    pub fn new() -> Self {
        PowerConnCore {
            e: f64::NAN,
            spec_e: false,
        }
    }
}

impl Default for PowerConnCore {
    fn default() -> Self {
        Self::new()
    }
}

/// A power connection: carries an energy flow `E` between power connectors.
///
/// Mirrors `tespy.connections.powerconnection.PowerConnection`.
#[derive(Debug, Clone, PartialEq)]
pub struct PowerConnection {
    /// The connection base (port graph bookkeeping).
    pub base: ConnectionBase,
    /// Energy flow `E`, W.
    pub core: PowerConnCore,
}

impl PowerConnection {
    /// Create a power connection.
    pub fn new(
        id: ConnId,
        label: &str,
        source: (CompId, String),
        target: (CompId, String),
    ) -> Self {
        PowerConnection {
            base: ConnectionBase::new(id, label, source, target),
            core: PowerConnCore::new(),
        }
    }

    /// Set the energy flow (SI, W) as a given value.
    pub fn set_e(&mut self, e_si: f64) {
        self.core.e = e_si;
        self.core.spec_e = true;
    }

    /// The current energy flow (SI, W).
    pub fn e(&self) -> f64 {
        self.core.e
    }

    /// Whether the energy flow is specified.
    pub fn is_specified(&self) -> bool {
        self.core.spec_e
    }
}

/// A heat connection: a power connection whose energy flow is heat transfer.
///
/// Mirrors `tespy.connections.heatconnection.HeatConnection`. Structurally
/// identical to [`PowerConnection`]; the type carries the heat semantics for the
/// port graph and reporting.
#[derive(Debug, Clone, PartialEq)]
pub struct HeatConnection {
    /// The connection base (port graph bookkeeping).
    pub base: ConnectionBase,
    /// Energy flow `E`, W (heat transfer rate).
    pub core: PowerConnCore,
}

impl HeatConnection {
    /// Create a heat connection.
    pub fn new(
        id: ConnId,
        label: &str,
        source: (CompId, String),
        target: (CompId, String),
    ) -> Self {
        HeatConnection {
            base: ConnectionBase::new(id, label, source, target),
            core: PowerConnCore::new(),
        }
    }

    /// Set the heat transfer rate (SI, W) as a given value.
    pub fn set_e(&mut self, e_si: f64) {
        self.core.e = e_si;
        self.core.spec_e = true;
    }

    /// The current heat transfer rate (SI, W).
    pub fn e(&self) -> f64 {
        self.core.e
    }

    /// Whether the heat transfer rate is specified.
    pub fn is_specified(&self) -> bool {
        self.core.spec_e
    }
}

/// A reference to another connection's property, mirroring
/// `tespy.connections.connection.Ref`.
///
/// TESPy references an unknown property of one connection to another:
///
/// ```text
/// value = ref_value * factor + delta
/// ```
///
/// In Rust the reference is resolved during presolve: when the referenced
/// quantity is known, it is written into the target connection (as a
/// specification). `delta` is given in SI units here.
#[derive(Debug, Clone, PartialEq)]
pub struct Ref {
    /// The referenced connection.
    pub obj: ConnId,
    /// The referenced quantity.
    pub quantity: crate::units::Quantity,
    /// Multiplicative factor.
    pub factor: f64,
    /// Additive delta (SI units).
    pub delta: f64,
}

impl Ref {
    /// Create a reference to `obj`'s mass flow with the given factor and delta.
    pub fn new(obj: ConnId, factor: f64, delta: f64) -> Self {
        Ref {
            obj,
            quantity: crate::units::Quantity::MassFlow,
            factor,
            delta,
        }
    }

    /// Create a reference to `obj`'s specified `quantity` with the given factor and delta.
    pub fn with_quantity(
        obj: ConnId,
        quantity: crate::units::Quantity,
        factor: f64,
        delta: f64,
    ) -> Self {
        Ref {
            obj,
            quantity,
            factor,
            delta,
        }
    }

    /// Resolve the reference against a connection's value and write it back.
    ///
    /// `value_of` returns the referenced quantity's SI value (e.g. mass flow),
    /// and `set_value` stores the computed value into the target connection.
    pub fn resolve(
        &self,
        value_of: impl Fn(ConnId) -> f64,
        mut set_value: impl FnMut(f64),
    ) {
        let v = value_of(self.obj);
        if v.is_finite() {
            set_value(v * self.factor + self.delta);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn power_connection_set_e() {
        let mut pc = PowerConnection::new(ConnId(0), "pc", (CompId(0), "out1".into()), (CompId(1), "in1".into()));
        assert!(!pc.is_specified());
        pc.set_e(500.0);
        assert!(pc.is_specified());
        assert_eq!(pc.e(), 500.0);
    }

    #[test]
    fn heat_connection_set_e() {
        let mut hc = HeatConnection::new(ConnId(1), "hc", (CompId(0), "out1".into()), (CompId(1), "in1".into()));
        hc.set_e(-200.0);
        assert!(hc.is_specified());
        assert_eq!(hc.e(), -200.0);
    }

    #[test]
    fn ref_resolves_value() {
        let mut target_val = 0.0;
        let ref_obj = Ref::new(ConnId(7), 2.0, 10.0);
        ref_obj.resolve(|_| 100.0, |v| target_val = v);
        assert!((target_val - (100.0 * 2.0 + 10.0)).abs() < 1e-9);
    }

    #[test]
    fn ref_skips_non_finite() {
        let mut target_val = f64::NAN;
        let ref_obj = Ref::new(ConnId(7), 2.0, 10.0);
        ref_obj.resolve(|_| f64::NAN, |v| target_val = v);
        assert!(target_val.is_nan());
    }

    #[test]
    fn ref_with_quantity_sets_quantity_and_resolves() {
        let ref_obj = Ref::with_quantity(
            ConnId(3),
            crate::units::Quantity::Pressure,
            1.5,
            200.0,
        );
        assert_eq!(ref_obj.obj, ConnId(3));
        assert_eq!(ref_obj.quantity, crate::units::Quantity::Pressure);
        assert_eq!(ref_obj.factor, 1.5);
        assert_eq!(ref_obj.delta, 200.0);

        let default_ref = Ref::new(ConnId(3), 1.0, 0.0);
        assert_eq!(default_ref.quantity, crate::units::Quantity::MassFlow);

        let mut target_val = 0.0;
        ref_obj.resolve(|_| 1000.0, |v| target_val = v);
        assert!((target_val - 1700.0).abs() < 1e-9);
    }
}
