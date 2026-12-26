//! `Source` and `Sink` — the boundary components of a network.
//!
//! A [`Source`] provides a stream (a single fluid outlet); a [`Sink`]
//! receives a stream (a single fluid inlet). Neither contributes equations:
//! the stream state is specified on the connection itself. They exist so the
//! network graph has explicit boundary nodes, mirroring TESPy.

use super::base::{Component, ComponentBase, CompId, EquationKey};
use crate::connections::ConnId;

/// A source: a single fluid outlet port.
#[derive(Debug, Clone)]
pub struct Source {
    pub base: ComponentBase,
}

impl Source {
    /// Create a source with the given handle and label.
    pub fn new(id: CompId, label: &str) -> Self {
        Source {
            base: ComponentBase::new(id, label),
        }
    }
}

impl Component for Source {
    fn base(&self) -> &ComponentBase {
        &self.base
    }
    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base
    }
    fn kind(&self) -> &str {
        "Source"
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
    fn as_any_mut(&mut self) -> &mut dyn std::any::Any {
        self
    }
    fn equation_keys(&self) -> Vec<EquationKey> {
        Vec::new()
    }
    fn eval_residual(
        &self,
        _key: &EquationKey,
        _conns: &[crate::connections::Connection],
        _backend: &dyn crate::fluid::FluidBackend,
    ) -> Option<f64> {
        None
    }
    fn dependents(&self, _key: &EquationKey) -> Vec<(ConnId, crate::units::Quantity)> {
        Vec::new()
    }
}

/// A sink: a single fluid inlet port.
#[derive(Debug, Clone)]
pub struct Sink {
    pub base: ComponentBase,
}

impl Sink {
    /// Create a sink with the given handle and label.
    pub fn new(id: CompId, label: &str) -> Self {
        Sink {
            base: ComponentBase::new(id, label),
        }
    }
}

impl Component for Sink {
    fn base(&self) -> &ComponentBase {
        &self.base
    }
    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base
    }
    fn kind(&self) -> &str {
        "Sink"
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
    fn as_any_mut(&mut self) -> &mut dyn std::any::Any {
        self
    }
    fn equation_keys(&self) -> Vec<EquationKey> {
        Vec::new()
    }
    fn eval_residual(
        &self,
        _key: &EquationKey,
        _conns: &[crate::connections::Connection],
        _backend: &dyn crate::fluid::FluidBackend,
    ) -> Option<f64> {
        None
    }
    fn dependents(&self, _key: &EquationKey) -> Vec<(ConnId, crate::units::Quantity)> {
        Vec::new()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn source_has_no_equations() {
        let s = Source::new(CompId(0), "src");
        assert_eq!(s.kind(), "Source");
        assert!(s.equation_keys().is_empty());
    }

    #[test]
    fn sink_has_no_equations() {
        let s = Sink::new(CompId(1), "snk");
        assert_eq!(s.kind(), "Sink");
        assert!(s.equation_keys().is_empty());
    }
}
