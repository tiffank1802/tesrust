//! The solver: structural analysis, presolve and Newton iteration.
//!
//! This module implements the solver pipeline described in `ARCHITECTURE.md`
//! §2.3 and `DIRECTIVES.md` §4. For the Phase-1 vertical slice it provides:
//!
//! - [`Network`]: owns the connection and component lists.
//! - [`StructureGraph`]: the incidence structure used for block detection.
//! - [`newton`]: a Newton solver with numerically-computed Jacobian entries
//!   using the exact TESPy differentiation step sizes (`1e-5` for the primary
//!   pass, `0.1` / `0.01` as TESPy uses them for its tier-based derivatives).
//!
//! The full Dulmage–Mendelsohn decomposition and three-level starting are
//! scaffolded here; the Phase-1 slice drives them with the single-component
//! (`Source → Pump → Sink`) structure.

mod decompose;
mod newton;
mod network;
mod sparse;
mod structure;

pub use decompose::{Block, BlockDriver, BlockStatus, DulmageMendelsohn};
pub use newton::newton_solve;
pub use network::{DesignOffdesignRule, DesignState, Network};
pub use sparse::{newton_solve_with_jac, SparseMatrix};
pub use structure::StructureGraph;

/// The exact differentiation step sizes TESPy uses (DIRECTIVES.md §4).
pub mod steps {
    /// Primary numerical-derivative step.
    pub const DH: f64 = 1e-5;
    /// Tier-1 step (large perturbation, used for coarse derivatives).
    pub const DH_TIER1: f64 = 0.1;
    /// Tier-2 step (medium perturbation).
    pub const DH_TIER2: f64 = 0.01;
}

/// Network solve status codes (DIRECTIVES.md §4).
///
/// Mirrors TESPy's `nw.status` values.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(u32)]
pub enum Status {
    /// Converged successfully.
    Success = 0,
    /// Not converged (initial/iteration failure).
    NotConverged = 1,
    /// Non-convergence (status 2 in TESPy).
    NonConvergence = 2,
    /// Calculation aborted (status 3).
    Aborted = 3,
    /// Over-determined system (status 11).
    OverDetermined = 11,
    /// Under-determined system (status 12).
    UnderDetermined = 12,
    /// Solver setup error (status 20).
    SetupError = 20,
}

impl Status {
    /// The integer code TESPy reports.
    pub fn code(self) -> u32 {
        self as u32
    }
}
