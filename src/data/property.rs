//! Component- and fluid-property data containers.
//!
//! - [`ComponentProperties`] (`dc_cp`): the scalar parameters of a component
//!   (power, pressure ratio, efficiency, …). Each entry is a
//!   [`SimpleDataContainer`](super::SimpleDataContainer) carrying the value,
//!   display value and metadata.
//! - [`FluidProperties`] (`dc_prop`): the derived thermodynamic properties of
//!   a connection (temperature, entropy, specific volume, …). These are
//!   *computed* values, not user inputs.

use super::simple::SimpleDataContainer;

/// The scalar parameters of a component.
///
/// A map of parameter name to [`SimpleDataContainer`]. The set of keys is
/// fixed per component type (see the `PARITY.md` inventory); this container
/// is generic so components can share it.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct ComponentProperties {
    /// Parameter name → container.
    pub params: std::collections::BTreeMap<String, SimpleDataContainer>,
}

impl ComponentProperties {
    /// Create an empty container.
    pub fn new() -> Self {
        ComponentProperties {
            params: std::collections::BTreeMap::new(),
        }
    }

    /// Get a parameter by name.
    pub fn get(&self, name: &str) -> Option<&SimpleDataContainer> {
        self.params.get(name)
    }

    /// Insert or overwrite a parameter.
    pub fn set(&mut self, name: &str, container: SimpleDataContainer) {
        self.params.insert(name.to_string(), container);
    }
}

/// The derived thermodynamic properties of a connection.
///
/// These are computed by the fluid backend from `(p, h, fluid)` and are not
/// directly set by the user. Values are in SI base units.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct FluidProperties {
    /// Temperature, K.
    pub temperature: Option<f64>,
    /// Specific entropy, J/(kg·K).
    pub entropy: Option<f64>,
    /// Specific volume, m³/kg.
    pub specific_volume: Option<f64>,
    /// Vapor mass fraction, dimensionless.
    pub vapor_fraction: Option<f64>,
    /// Dew temperature, K.
    pub dew_temperature: Option<f64>,
    /// Bubble temperature, K.
    pub bubble_temperature: Option<f64>,
    /// Mass flow, kg/s (copied here for convenience).
    pub mass_flow: Option<f64>,
    /// Volume flow, m³/s.
    pub volume_flow: Option<f64>,
}

impl FluidProperties {
    /// Create an empty (unknown) property bundle.
    pub fn new() -> Self {
        FluidProperties::default()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn component_properties_insert_get() {
        let mut cp = ComponentProperties::new();
        cp.set("eta_s", SimpleDataContainer::with_value(0.8, 0.8, None));
        assert_eq!(cp.get("eta_s").map(|c| c.val_si), Some(Some(0.8)));
        assert!(cp.get("missing").is_none());
    }

    #[test]
    fn fluid_properties_default() {
        let fp = FluidProperties::new();
        assert!(fp.temperature.is_none());
    }
}
