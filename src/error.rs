//! Error types mirroring TESPy's exception hierarchy, powered by `thiserror`.
//!
//! TESPy raises `TESPyNetworkError`, `TESPyConnectionError`,
//! `TESPyComponentError` and `TESPyConvergenceError` (all subclasses of
//! `TESPyError`). This module provides the Rust equivalents so that callers can
//! match on the specific failure category.

use thiserror::Error;

/// Top-level error enum for all tesrust failures.
#[derive(Debug, Clone, Error)]
pub enum TESPyError {
    /// Network-level problem: over/under-determined system, bad topology,
    /// missing fluid information, duplicate specifications, …
    #[error("TESPyNetworkError: {0}")]
    Network(String),
    /// A single connection was configured inconsistently.
    #[error("TESPyConnectionError: {0}")]
    Connection(String),
    /// A single component was configured inconsistently.
    #[error("TESPyComponentError: {0}")]
    Component(String),
    /// The solver did not converge.
    #[error("TESPyConvergenceError: {0}")]
    Convergence(String),
}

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
#[derive(Debug, Clone, Error)]
#[error("TESPyNetworkError: {0}")]
pub struct TESPyNetworkError(pub String);

/// A connection was configured inconsistently.
#[derive(Debug, Clone, Error)]
#[error("TESPyConnectionError: {0}")]
pub struct TESPyConnectionError(pub String);

/// A component was configured inconsistently.
#[derive(Debug, Clone, Error)]
#[error("TESPyComponentError: {0}")]
pub struct TESPyComponentError(pub String);

/// The solver did not converge to a solution.
#[derive(Debug, Clone, Error)]
#[error("TESPyConvergenceError: {0}")]
pub struct TESPyConvergenceError(pub String);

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
