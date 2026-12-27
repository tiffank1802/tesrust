//! tesrust — a Rust port of [TESPy](https://github.com/oese/tespy) `v0.11.4`.
//!
//! The crate models thermodynamic systems (power plants, refrigeration cycles,
//! …) as networks of [`Connection`]s and [`Component`]s, and solves the
//! non-linear system of equations with the same solver structure as TESPy:
//! structural analysis (Dulmage–Mendelsohn decomposition), three-level
//! starting, and a block-wise Newton solver.
//!
//! The layout is a single crate split by module, mirroring the TESPy source
//! tree (see `ARCHITECTURE.md` §3). The public surface is re-exported through
//! the [`prelude`].

pub mod characteristics;
pub mod components;
pub mod connections;
pub mod data;
pub mod diagrams;
pub mod error;
pub mod exergy;
pub mod fitting;
pub mod fluid;
pub mod io;
pub mod optimization;
pub mod solver;
pub mod sweep;
pub mod units;
#[cfg(target_arch = "wasm32")]
pub mod wasm;

/// Commonly used types, re-exported for convenience.
pub mod prelude {
    pub use crate::error::{
        TESPyComponentError, TESPyConnectionError, TESPyConvergenceError, TESPyNetworkError,
        TESPyError,
    };
    pub use crate::units::{Units, SI_UNITS};
}
