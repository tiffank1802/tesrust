//! [`FluidComposition`] — the `dc_flu` fluid-composition container.
//!
//! A connection carries a fluid vector: a mass-fraction per network fluid.
//! TESPy stores this as a dict keyed by fluid name; the Rust equivalent is a
//! vector parallel to the network's fluid list (indexed by fluid index) plus
//! a lookup for names.

/// A fluid composition vector: mass fractions over the network fluids.
///
/// `mass_fractions` is parallel to the network's ordered fluid list; entries
/// are mass fractions that sum to 1.0 (enforced by the fluid-balance check).
#[derive(Debug, Clone, PartialEq)]
pub struct FluidComposition {
    /// Ordered list of fluid names, matching the network fluid list.
    pub fluids: Vec<String>,
    /// Mass fraction for each fluid, parallel to `fluids`.
    pub mass_fractions: Vec<f64>,
}

impl FluidComposition {
    /// Create an empty composition (no fluids).
    pub fn new() -> Self {
        FluidComposition {
            fluids: Vec::new(),
            mass_fractions: Vec::new(),
        }
    }

    /// Create a composition from a name→fraction mapping.
    ///
    /// The order of `fluids` is preserved from the map iteration; callers that
    /// need a canonical order should construct with an explicit fluid list.
    pub fn from_map(map: &[(String, f64)]) -> Self {
        let fluids: Vec<String> = map.iter().map(|(n, _)| n.clone()).collect();
        let mass_fractions: Vec<f64> = map.iter().map(|(_, f)| *f).collect();
        FluidComposition { fluids, mass_fractions }
    }

    /// Mass fraction of the fluid at `index`.
    pub fn get(&self, index: usize) -> Option<f64> {
        self.mass_fractions.get(index).copied()
    }

    /// Index of a fluid by name, or `None` if absent.
    pub fn index_of(&self, name: &str) -> Option<usize> {
        self.fluids.iter().position(|f| f == name)
    }

    /// Sum of all mass fractions (should be ~1.0 for a complete composition).
    pub fn sum(&self) -> f64 {
        self.mass_fractions.iter().sum()
    }

    /// Whether this composition is empty (no fluids assigned).
    pub fn is_empty(&self) -> bool {
        self.fluids.is_empty()
    }
}

impl Default for FluidComposition {
    fn default() -> Self {
        FluidComposition::new()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn from_map_and_lookup() {
        let fc = FluidComposition::from_map(&[
            ("water".to_string(), 0.5),
            ("air".to_string(), 0.5),
        ]);
        assert_eq!(fc.index_of("water"), Some(0));
        assert_eq!(fc.index_of("air"), Some(1));
        assert_eq!(fc.index_of("R134a"), None);
        assert_eq!(fc.get(0), Some(0.5));
        assert!((fc.sum() - 1.0).abs() < 1e-12);
    }

    #[test]
    fn empty_composition() {
        let fc = FluidComposition::new();
        assert!(fc.is_empty());
        assert_eq!(fc.sum(), 0.0);
    }
}
