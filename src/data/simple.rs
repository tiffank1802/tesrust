//! [`SimpleDataContainer`] — a minimal scalar value container.
//!
//! Mirrors TESPy's `dc_simple`, used for parameters that carry a single
//! scalar (possibly unset) value, e.g. a simple numeric attribute without a
//! characteristic attached.

/// A simple scalar data container.
///
/// Holds the value in SI units (`val_si`) and the display value (`val`), plus
/// whether it has been set and whether it is a solver variable.
#[derive(Debug, Clone, PartialEq)]
pub struct SimpleDataContainer {
    /// Value in SI base units.
    pub val_si: Option<f64>,
    /// Value in display units.
    pub val: Option<f64>,
    /// Whether the user explicitly set this parameter.
    pub is_set: bool,
    /// Whether this parameter is a solver variable.
    pub is_var: bool,
    /// Unit string, if any.
    pub unit: Option<String>,
}

impl SimpleDataContainer {
    /// Create an unset container.
    pub fn new() -> Self {
        SimpleDataContainer {
            val_si: None,
            val: None,
            is_set: false,
            is_var: false,
            unit: None,
        }
    }

    /// Create a set container with a value.
    pub fn with_value(val_si: f64, val: f64, unit: Option<String>) -> Self {
        SimpleDataContainer {
            val_si: Some(val_si),
            val: Some(val),
            is_set: true,
            is_var: false,
            unit,
        }
    }

    /// Whether the container holds a usable value.
    pub fn has_value(&self) -> bool {
        self.val_si.map_or(false, |v| !v.is_nan())
    }
}

impl Default for SimpleDataContainer {
    fn default() -> Self {
        SimpleDataContainer::new()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn unset_has_no_value() {
        let c = SimpleDataContainer::new();
        assert!(!c.has_value());
        assert!(!c.is_set);
    }

    #[test]
    fn set_holds_value() {
        let c = SimpleDataContainer::with_value(1e5, 1.0, Some("bar".into()));
        assert!(c.has_value());
        assert!(c.is_set);
        assert_eq!(c.val_si, Some(1e5));
    }
}
