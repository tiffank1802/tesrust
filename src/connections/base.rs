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
    /// Dew-point temperature `T_dew` is fixed.
    pub td_dew: bool,
    /// Bubble-point temperature `T_bubble` is fixed.
    pub td_bubble: bool,
}

impl Spec {
    /// Whether any quantity is specified.
    pub fn any(&self) -> bool {
        self.m || self.p || self.h || self.t || self.v || self.x || self.td_dew || self.td_bubble
    }

    /// Whether enthalpy is fixed by a derived thermodynamic specification
    /// (`T`, `v`, `x`, `td_dew`, or `td_bubble`) rather than a direct `h` spec.
    pub fn has_derived_h(&self) -> bool {
        self.t || self.v || self.x || self.td_dew || self.td_bubble
    }

    /// Whether enthalpy is fixed (either directly via `h` or indirectly via
    /// `T`, `v`, `x`, `td_dew`, or `td_bubble`).
    pub fn fixes_enthalpy(&self) -> bool {
        self.h || self.has_derived_h()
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
    /// Specific temperature, K (stored when a temperature spec is set).
    pub t_spec: f64,
    /// Specific volume, m³/kg (stored when a `v` spec is set).
    pub v_spec: f64,
    /// Vapor fraction (stored when an `x` spec is set).
    pub x_spec: f64,
    /// Dew-point temperature, K (stored when a `td_dew` spec is set).
    pub td_dew_spec: f64,
    /// Bubble-point temperature, K (stored when a `td_bubble` spec is set).
    pub td_bubble_spec: f64,
    /// Derived temperature, K (populated by post-processing).
    pub t: f64,
    /// Derived specific volume, m³/kg (populated by post-processing).
    pub v: f64,
    /// Derived specific entropy, J/(kg·K) (populated by post-processing).
    pub s: f64,
    /// Derived volumetric flow rate `m * v`, m³/s (populated by post-processing).
    pub vol: f64,
    /// Derived dew-point temperature, K (populated by post-processing).
    pub t_dew: f64,
    /// Derived bubble-point temperature, K (populated by post-processing).
    pub t_bubble: f64,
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
            t_spec: f64::NAN,
            v_spec: f64::NAN,
            x_spec: f64::NAN,
            td_dew_spec: f64::NAN,
            td_bubble_spec: f64::NAN,
            t: f64::NAN,
            v: f64::NAN,
            s: f64::NAN,
            vol: f64::NAN,
            t_dew: f64::NAN,
            t_bubble: f64::NAN,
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
        self.base.spec.t = false;
        self.base.spec.v = false;
        self.base.spec.x = false;
        self.base.spec.td_dew = false;
        self.base.spec.td_bubble = false;
    }

    /// Set the temperature specification (stored as a flag and value; `h` is
    /// resolved from `(p, T, fluid)` during presolve).
    ///
    /// Invalidates any previously anchored `h` value so re-solving a network
    /// with an updated temperature always recomputes `h(p, T)`.
    pub fn set_t(&mut self, t_si: f64) {
        self.base.t_spec = t_si;
        self.base.spec.t = true;
        self.base.spec.h = false;
        self.base.spec.v = false;
        self.base.spec.x = false;
        self.base.spec.td_dew = false;
        self.base.spec.td_bubble = false;
        self.base.h = f64::NAN;
    }

    /// Set the mass flow specification in a given unit (e.g. `"kg/s"`, `"t/h"`, `"kg/h"`).
    pub fn set_m_unit(&mut self, val: f64, unit: &str) -> Result<(), String> {
        let si = crate::units::convert_to_si(crate::units::Quantity::MassFlow, val, unit)?;
        self.set_m(si);
        Ok(())
    }

    /// Set the pressure specification in a given unit (e.g. `"bar"`, `"MPa"`, `"kPa"`, `"Pa"`).
    pub fn set_p_unit(&mut self, val: f64, unit: &str) -> Result<(), String> {
        let si = crate::units::convert_to_si(crate::units::Quantity::Pressure, val, unit)?;
        self.set_p(si);
        Ok(())
    }

    /// Set the enthalpy specification in a given unit (e.g. `"kJ/kg"`, `"J/kg"`, `"MJ/kg"`).
    pub fn set_h_unit(&mut self, val: f64, unit: &str) -> Result<(), String> {
        let si = crate::units::convert_to_si(crate::units::Quantity::Enthalpy, val, unit)?;
        self.set_h(si);
        Ok(())
    }

    /// Set the temperature specification in a given unit (e.g. `"C"`, `"degC"`, `"K"`, `"F"`).
    pub fn set_t_unit(&mut self, val: f64, unit: &str) -> Result<(), String> {
        let si = crate::units::convert_to_si(crate::units::Quantity::Temperature, val, unit)?;
        self.set_t(si);
        Ok(())
    }

    /// Set the specific-volume specification (m³/kg).
    pub fn set_v(&mut self, v_si: f64) {
        self.base.v_spec = v_si;
        self.base.spec.v = true;
        self.base.spec.h = false;
        self.base.spec.t = false;
        self.base.spec.x = false;
        self.base.spec.td_dew = false;
        self.base.spec.td_bubble = false;
        self.base.h = f64::NAN;
    }

    /// Set the vapor-fraction specification.
    pub fn set_x(&mut self, x: f64) {
        self.base.x_spec = x;
        self.base.spec.x = true;
        self.base.spec.h = false;
        self.base.spec.t = false;
        self.base.spec.v = false;
        self.base.spec.td_dew = false;
        self.base.spec.td_bubble = false;
        self.base.h = f64::NAN;
    }

    /// Set the dew-point-temperature specification (K).
    pub fn set_td_dew(&mut self, t: f64) {
        self.base.td_dew_spec = t;
        self.base.spec.td_dew = true;
        self.base.spec.h = false;
        self.base.spec.t = false;
        self.base.spec.v = false;
        self.base.spec.x = false;
        self.base.spec.td_bubble = false;
        self.base.h = f64::NAN;
    }

    /// Set the bubble-point-temperature specification (K).
    pub fn set_td_bubble(&mut self, t: f64) {
        self.base.td_bubble_spec = t;
        self.base.spec.td_bubble = true;
        self.base.spec.h = false;
        self.base.spec.t = false;
        self.base.spec.v = false;
        self.base.spec.x = false;
        self.base.spec.td_dew = false;
        self.base.h = f64::NAN;
    }

    /// Resolve the connection's enthalpy from a specific-volume spec:
    /// given `(p, v)` compute `h` via the backend.
    pub fn h_from_v(&self, backend: &dyn FluidBackend) -> Option<f64> {
        let fluid = self.base.fluid.fluids.first()?;
        if self.base.p.is_nan() || self.base.v_spec.is_nan() {
            return None;
        }
        // v = R*T/p  =>  T = v*p/R (ideal-gas); use backend.t_ph via an
        // inversion: solve h such that v(p, h) == v_spec.
        backend.h_from_v_p(fluid, self.base.p, self.base.v_spec).ok()
    }

    /// Resolve the connection's enthalpy from a vapor-fraction spec:
    /// given `(p, x)` compute `h` via the backend.
    pub fn h_from_x(&self, backend: &dyn FluidBackend) -> Option<f64> {
        let fluid = self.base.fluid.fluids.first()?;
        if self.base.p.is_nan() {
            return None;
        }
        backend.h_pq(fluid, self.base.p, self.base.x_spec).ok()
    }

    /// Resolve the connection's enthalpy from a dew-point-temperature spec:
    /// at `T_dew` and `p`, the fluid is saturated vapor.
    pub fn h_from_td_dew(&self, backend: &dyn FluidBackend) -> Option<f64> {
        let fluid = self.base.fluid.fluids.first()?;
        if self.base.p.is_nan() {
            return None;
        }
        backend.h_pt(fluid, self.base.p, self.base.td_dew_spec).ok()
    }

    /// Resolve the connection's enthalpy from a bubble-point-temperature spec:
    /// at `T_bubble` and `p`, the fluid is saturated liquid.
    pub fn h_from_td_bubble(&self, backend: &dyn FluidBackend) -> Option<f64> {
        let fluid = self.base.fluid.fluids.first()?;
        if self.base.p.is_nan() {
            return None;
        }
        backend.h_pt(fluid, self.base.p, self.base.td_bubble_spec).ok()
    }

    /// Resolve the connection's enthalpy from its temperature specification
    /// using the ideal-gas [`MockFluidBackend`](crate::fluid::MockFluidBackend).
    ///
    /// Deprecated: prefer [`Connection::h_from_t_resolved`] with an explicit
    /// [`FluidBackend`].
    #[deprecated(
        since = "0.2.0",
        note = "uses the ideal-gas MockFluidBackend; use Connection::h_from_t_resolved(backend, t_si) instead"
    )]
    pub fn h_from_t(&self, t_si: f64) -> Option<f64> {
        let fluid = self.base.fluid.fluids.first()?;
        let backend = crate::fluid::MockFluidBackend::new();
        backend.h_pt(fluid, self.base.p, t_si).ok()
    }

    /// Resolve the connection's enthalpy from its temperature specification
    /// using an explicit backend (used by the network presolve).
    pub fn h_from_t_resolved(&self, backend: &dyn FluidBackend, t_si: f64) -> Option<f64> {
        let fluid = self.base.fluid.fluids.first()?;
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

    /// Populate derived post-processing fields (`t`, `s`, `v`, `vol`, `t_dew`,
    /// `t_bubble`) from `(p, h, fluid)` via the fluid backend.
    pub fn calc_results(&mut self, backend: &dyn FluidBackend) {
        if !(self.base.p.is_finite() && self.base.h.is_finite()) {
            return;
        }
        let Some(fluid) = self.base.fluid.fluids.first() else {
            return;
        };
        if let Ok(bundle) = backend.t_ph(fluid, self.base.p, self.base.h) {
            self.base.t = bundle.t;
            self.base.s = bundle.s;
            self.base.v = bundle.v;
            if self.base.m.is_finite() {
                self.base.vol = self.base.m * bundle.v;
            }
        }
        self.base.t_dew = backend.t_dew(fluid, self.base.p).unwrap_or(f64::NAN);
        self.base.t_bubble = backend.t_bubble(fluid, self.base.p).unwrap_or(f64::NAN);
    }

    /// The connection's temperature (K) from `(p, h)` via the backend.
    pub fn temperature(&self, backend: &dyn FluidBackend) -> Option<f64> {
        let fluid = self.base.fluid.fluids.first()?;
        if self.base.p.is_nan() || self.base.h.is_nan() {
            return None;
        }
        backend.t_ph(fluid, self.base.p, self.base.h).ok().map(|b| b.t)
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

    #[test]
    fn calc_results_populates_derived_properties() {
        let backend = crate::fluid::MockFluidBackend::new();
        let mut c = Connection::new(ConnectionBase::new(
            ConnId(0),
            "stream",
            (CompId(0), "out1".into()),
            (CompId(1), "in1".into()),
        ));
        c.base_mut().fluid = FluidComposition::from_map(&[("water".to_string(), 1.0)]);
        c.set_m(2.5);
        c.set_p(1e5);
        c.set_h(0.0);

        c.calc_results(&backend);

        let expected = backend.t_ph("water", 1e5, 0.0).unwrap();
        assert!((c.base().t - expected.t).abs() < 1e-9);
        assert!((c.base().s - expected.s).abs() < 1e-9);
        assert!((c.base().v - expected.v).abs() < 1e-9);
        assert!((c.base().vol - 2.5 * expected.v).abs() < 1e-9);
        assert!(c.base().t_dew.is_finite());
        assert!(c.base().t_bubble.is_finite());
    }
}
