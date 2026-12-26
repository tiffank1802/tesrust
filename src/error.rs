//! Error types mirroring TESPy's exception hierarchy.
//!
//! TESPy raises `TESPyNetworkError`, `TESPyConnectionError`,
//! `TESPyComponentError` and `TESPyConvergenceError` (all subclasses of
//! `TESPyError`). This module provides the Rust equivalents so that callers can
//! match on the specific failure category.

use std::fmt;

/// Top-level error enum for all tesrust failures.
#[derive(Debug, Clone)]
pub enum TESPyError {
    /// Network-level problem: over/under-determined system, bad topology,
    /// missing fluid information, duplicate specifications, …
    Network(String),
    /// A single connection was configured inconsistently.
    Connection(String),
    /// A single component was configured inconsistently.
    Component(String),
    /// The solver did not converge.
    Convergence(String),
}

impl fmt::Display for TESPyError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            TESPyError::Network(msg) => write!(f, "TESPyNetworkError: {msg}"),
            TESPyError::Connection(msg) => write!(f, "TESPyConnectionError: {msg}"),
            TESPyError::Component(msg) => write!(f, "TESPyComponentError: {msg}"),
            TESPyError::Convergence(msg) => write!(f, "TESPyConvergenceError: {msg}"),
        }
    }
}

impl std::error::Error for TESPyError {}

impl From<TESPyNetworkError> for TESPyError {
    fn from(e: TESPyNetworkError) -> Self {
        TESPyError::Network(e.0)
    }
}

impl From<TESPyConnectionError> for TESPyError {
    fn from(e: TESPyConnectionError) -> Self {
        TESPyError::Connection(e.0)
    }
}

impl From<TESPyComponentError> for TESPyError {
    fn from(e: TESPyComponentError) -> Self {
        TESPyError::Component(e.0)
    }
}

impl From<TESPyConvergenceError> for TESPyError {
    fn from(e: TESPyConvergenceError) -> Self {
        TESPyError::Convergence(e.0)
    }
}

/// Convenience alias used across the crate.
pub type Result<T> = std::result::Result<T, TESPyError>;

/// Network-level failure (over/under-determined system, topology issues, …).
#[derive(Debug, Clone)]
pub struct TESPyNetworkError(pub String);

impl fmt::Display for TESPyNetworkError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "TESPyNetworkError: {}", self.0)
    }
}

impl std::error::Error for TESPyNetworkError {}

/// A connection was configured inconsistently.
#[derive(Debug, Clone)]
pub struct TESPyConnectionError(pub String);

impl fmt::Display for TESPyConnectionError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "TESPyConnectionError: {}", self.0)
    }
}

impl std::error::Error for TESPyConnectionError {}

/// A component was configured inconsistently.
#[derive(Debug, Clone)]
pub struct TESPyComponentError(pub String);

impl fmt::Display for TESPyComponentError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "TESPyComponentError: {}", self.0)
    }
}

impl std::error::Error for TESPyComponentError {}

/// The solver did not converge to a solution.
#[derive(Debug, Clone)]
pub struct TESPyConvergenceError(pub String);

impl fmt::Display for TESPyConvergenceError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "TESPyConvergenceError: {}", self.0)
    }
}

impl std::error::Error for TESPyConvergenceError {}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn error_display_includes_category() {
        let e = TESPyError::Network("boom".into());
        assert_eq!(e.to_string(), "TESPyNetworkError: boom");
        let e = TESPyError::Convergence("no".into());
        assert_eq!(e.to_string(), "TESPyConvergenceError: no");
    }

    #[test]
    fn result_alias_works() {
        let r: Result<()> = Ok(());
        assert!(r.is_ok());
    }
}
