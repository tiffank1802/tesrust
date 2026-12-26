//! Data containers — the `dc_*` family.
//!
//! TESPy uses lightweight attribute containers to hold parameter state:
//! `dc_prop` (component properties), `dc_flu` (fluid composition),
//! `dc_simple` (simple scalar data), `dc_cc`/`dc_cm` (characteristic line /
//! map containers), and the grouped variants `dc_gcc`/`dc_gcp`.
//!
//! These containers carry the *value*, the *display value*, and metadata
//! (`is_set`, `is_var`, `unit`, `design`, …) that the solver and the fixture
//! dumper read. In Rust each container is a struct holding the fields it needs.

pub(crate) mod composition;
pub(crate) mod property;
mod simple;

pub use composition::FluidComposition;
pub use property::{ComponentProperties, FluidProperties};
pub use simple::SimpleDataContainer;
