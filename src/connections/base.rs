//! The connection base type and the `ConnId` handle.
//!
//! TESPy's `ConnectionBase` stores the variable values and the specification
//! flags; `Connection` extends it with derived-property bookkeeping. In Rust
//! the derived properties are recomputed on demand from the fluid backend, so
//! the base struct holds the primary unknowns (`m`, `p`, `h`) and the fluid
//! composition, plus the specification set.

use crate::data::composition::FluidComposition;
use crate::fluid::FluidBackend;
use crate::units::Units;

/// A stable handle to a connection stored in the network's connection `Vec`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct ConnId(pub usize);

/// Which primary quantity a connection has been specified on.
///
/// TESPy lets a user fix `m`, `p`, `h`, `T`, `v` or `x` on a connection. The
/// solver uses the spec set to know what is a free variable vs. determined.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Spec {
    /// Mass flow `m` is fixed.
    pub m: bool,
    /// Pressure `p` is fixed.
    pub p: bool,
    /// Enthalpy `h` is fixed.
    pub h: bool,
    /// Temperature `T` is fixed (implies an `h` spec after resolution).
    pub t: bool,
    /// Specific volume `v` is fixed.
    pub v: bool,
    /// Vapor fraction `x` is fixed.
    pub x: bool,
}

impl Spec {
    /// Whether any quantity is specified.
    pub fn any(&self) -> bool {
        self.m || self.p || self.h || self.t || self.v || self.x
    }
}

/// The base state of a connection: primary unknowns and fluid composition.
#[derive(Debug, Clone, PartialEq)]
pub struct ConnectionBase {
    /// Handle into the network's connection list.
    pub id: ConnId,
    /// User-facing label.
    pub label: String,
    /// Mass flow, kg/s.
    pub m: f64,
    /// Pressure, Pa.
    pub p: f64,
    /// Specific enthalpy, J/kg.
    pub h: f64,
    /// Fluid composition (mass fractions over the network fluid list).
    pub fluid: FluidComposition,
    /// Specification flags.
    pub spec: Spec,
    /// Source component and port.
    pub source: (crate::components::CompId, String),
    /// Target component and port.
    pub target: (crate::components::CompId, String),
}

impl ConnectionBase {
    /// Create a new connection with NaN unknowns (unsolved).
    pub fn new(
        id: ConnId,
        label: &str,
        source: (crate::components::CompId, String),
        target: (crate::components::CompId, String),
    ) -> Self {
        ConnectionBase {
            id,
            label: label.to_string(),
            m: f64::NAN,
            p: f64::NAN,
            h: f64::NAN,
            fluid: FluidComposition::new(),
            spec: Spec::default(),
            source,
            target,
        }
    }
}

/// A network connection with derived-property access.
///
/// Derived properties (`T`, `s`, `v`, …) are not stored; they are computed
/// from `(p, h, fluid)` via the fluid backend on demand. This keeps the solver
/// state minimal and avoids stale cached values.
#[derive(Debug, Clone, PartialEq)]
pub struct Connection {
    pub base: ConnectionBase,
}

impl Connection {
    /// Create a connection wrapping a [`ConnectionBase`].
    pub fn new(base: ConnectionBase) -> Self {
        Connection { base }
    }

    /// Borrow the base.
    pub fn base(&self) -> &ConnectionBase {
        &self.base
    }

    /// Mutable borrow of the base.
    pub fn base_mut(&mut self) -> &mut ConnectionBase {
        &mut self.base
    }

    /// Set the mass flow specification.
    pub fn set_m(&mut self, m_si: f64) {
        self.base.m = m_si;
        self.base.spec.m = true;
    }

    /// Set the pressure specification.
    pub fn set_p(&mut self, p_si: f64) {
        self.base.p = p_si;
        self.base.spec.p = true;
    }

    /// Set the enthalpy specification.
    pub fn set_h(&mut self, h_si: f64) {
        self.base.h = h_si;
        self.base.spec.h = true;
    }

    /// Set the temperature specification (stored as a flag; `h` is resolved
    /// from `(p, T, fluid)` during presolve).
    pub fn set_t(&mut self, t_si: f64) {
        self.base.spec.t = true;
        // Temperature anchors the enthalpy: resolve h now if p and fluid are
        // known, otherwise defer.
        if !self.base.p.is_nan() && !self.base.fluid.is_empty() {
            if let Some(h) = self.h_from_t(t_si) {
                self.base.h = h;
                self.base.spec.h = true;
            }
        }
    }

    /// Resolve the connection's enthalpy from its temperature specification
    /// using the fluid backend.
    pub fn h_from_t(&self, t_si: f64) -> Option<f64> {
        let fluid = self.base.fluid.fluids.first()?;
        let backend = crate::fluid::MockFluidBackend::new();
        backend.h_pt(fluid, self.base.p, t_si).ok()
    }

    /// Compute the derived property bundle for this connection.
    pub fn properties(&self, backend: &dyn FluidBackend, _units: &Units) -> Option<crate::fluid::PropertyBundle> {
        let fluid = self.base.fluid.fluids.first()?;
        if self.base.p.is_nan() || self.base.h.is_nan() {
            return None;
        }
        backend.t_ph(fluid, self.base.p, self.base.h).ok()
    }

    /// The display value of a quantity, via the unit system.
    pub fn display(&self, units: &Units, q: crate::units::Quantity) -> f64 {
        let si = match q {
            crate::units::Quantity::MassFlow => self.base.m,
            crate::units::Quantity::Pressure => self.base.p,
            crate::units::Quantity::Enthalpy => self.base.h,
            _ => f64::NAN,
        };
        units.to_display(q, si)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::components::CompId;

    #[test]
    fn new_connection_has_nan_unknowns() {
        let c = Connection::new(ConnectionBase::new(
            ConnId(0),
            "inc",
            (CompId(0), "out1".into()),
            (CompId(1), "in1".into()),
        ));
        assert!(c.base().m.is_nan());
        assert!(!c.base().spec.any());
    }

    #[test]
    fn set_specs_mark_specified() {
        let mut c = Connection::new(ConnectionBase::new(
            ConnId(0),
            "inc",
            (CompId(0), "out1".into()),
            (CompId(1), "in1".into()),
        ));
        c.set_m(1.0);
        c.set_p(1e5);
        assert!(c.base().spec.m);
        assert!(c.base().spec.p);
        assert!(c.base().spec.any());
        assert_eq!(c.base().m, 1.0);
        assert_eq!(c.base().p, 1e5);
    }
}
