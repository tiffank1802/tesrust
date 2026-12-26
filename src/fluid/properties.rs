//! Mixing rules and their registry.
//!
//! Mirrors TESPy's `MixingRuleRegistry` (ARCHITECTURE.md §7.2). Each rule
//! has two flags that gate whether the property layer may invert the
//! `T_ph` and `T_ps` relations; the `forced-gas` rule cannot invert either,
//! which changes the solver's variable choice.

/// A named mixing rule with inversion flags.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MixingRule {
    /// Rule name (e.g. `"ideal"`, `"ideal-cond"`, `"humidair"`).
    pub name: &'static str,
    /// Whether a `T_ph` inversion is allowed.
    pub t_ph_inversion: bool,
    /// Whether a `T_ps` inversion is allowed.
    pub t_ps_inversion: bool,
}

impl MixingRule {
    /// The `ideal` mixing rule.
    pub const IDEAL: MixingRule = MixingRule {
        name: "ideal",
        t_ph_inversion: true,
        t_ps_inversion: true,
    };
    /// The `ideal-cond` mixing rule (ideal, condensed phases).
    pub const IDEAL_COND: MixingRule = MixingRule {
        name: "ideal-cond",
        t_ph_inversion: true,
        t_ps_inversion: true,
    };
    /// The `incompressible` mixing rule.
    pub const INCOMPRESSIBLE: MixingRule = MixingRule {
        name: "incompressible",
        t_ph_inversion: true,
        t_ps_inversion: true,
    };
    /// The `forced-gas` mixing rule (no T inversion).
    pub const FORCED_GAS: MixingRule = MixingRule {
        name: "forced-gas",
        t_ph_inversion: false,
        t_ps_inversion: false,
    };
    /// The `humidair` mixing rule.
    pub const HUMIDAIR: MixingRule = MixingRule {
        name: "humidair",
        t_ph_inversion: true,
        t_ps_inversion: true,
    };

    /// Look up a rule by name, returning `None` if unknown.
    pub fn from_name(name: &str) -> Option<MixingRule> {
        match name {
            "ideal" => Some(MixingRule::IDEAL),
            "ideal-cond" => Some(MixingRule::IDEAL_COND),
            "incompressible" => Some(MixingRule::INCOMPRESSIBLE),
            "forced-gas" => Some(MixingRule::FORCED_GAS),
            "humidair" => Some(MixingRule::HUMIDAIR),
            _ => None,
        }
    }
}

/// A registry of mixing rules, keyed by name.
///
/// TESPy's registry is runtime-extensible; the Rust equivalent mirrors that
/// so alternative backends can register custom rules.
#[derive(Debug, Clone, Default)]
pub struct MixingRuleRegistry {
    rules: Vec<MixingRule>,
}

impl MixingRuleRegistry {
    /// Create an empty registry pre-populated with the TESPy defaults.
    pub fn with_defaults() -> Self {
        let mut r = MixingRuleRegistry { rules: Vec::new() };
        r.register(MixingRule::IDEAL);
        r.register(MixingRule::IDEAL_COND);
        r.register(MixingRule::INCOMPRESSIBLE);
        r.register(MixingRule::FORCED_GAS);
        r.register(MixingRule::HUMIDAIR);
        r
    }

    /// Register a rule (replacing an existing rule with the same name).
    pub fn register(&mut self, rule: MixingRule) {
        self.rules.retain(|r| r.name != rule.name);
        self.rules.push(rule);
    }

    /// Look up a rule by name.
    pub fn get(&self, name: &str) -> Option<MixingRule> {
        self.rules.iter().find(|r| r.name == name).copied()
    }

    /// All registered rules.
    pub fn all(&self) -> &[MixingRule] {
        &self.rules
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn defaults_present() {
        let reg = MixingRuleRegistry::with_defaults();
        assert_eq!(reg.get("ideal"), Some(MixingRule::IDEAL));
        assert_eq!(reg.get("ideal-cond"), Some(MixingRule::IDEAL_COND));
        assert_eq!(reg.get("forced-gas"), Some(MixingRule::FORCED_GAS));
        assert!(reg.get("nonexistent").is_none());
    }

    #[test]
    fn forced_gas_flags() {
        let fg = MixingRule::from_name("forced-gas").unwrap();
        assert!(!fg.t_ph_inversion);
        assert!(!fg.t_ps_inversion);
    }

    #[test]
    fn register_replaces() {
        let mut reg = MixingRuleRegistry::with_defaults();
        let custom = MixingRule {
            name: "ideal",
            t_ph_inversion: false,
            t_ps_inversion: true,
        };
        reg.register(custom);
        assert_eq!(reg.get("ideal"), Some(custom));
        assert_eq!(reg.all().len(), 5);
    }
}
