//! Fluid-property backends.
//!
//! Every thermodynamic property (temperature, entropy, specific volume, …)
//! is delegated to a [`FluidBackend`]. TESPy uses a single CoolProp-backed
//! implementation; the Rust port keeps the same abstraction so that a
//! deterministic [`MockFluidBackend`] can drive the solver in isolation
//! (DIRECTIVES.md §3), with the CoolProp FFI backend added later behind a
//! feature flag.

mod backend;
mod if97;
mod incompressible;
mod mock;
mod properties;

#[cfg(feature = "coolprop")]
mod coolprop;

pub use backend::{FluidBackend, Phase, PropertyBundle};
pub use if97::IF97Backend;
pub use incompressible::{IncompressibleBackend, IncompressibleFluidProps};
pub use mock::MockFluidBackend;
pub use properties::{MixingRule, MixingRuleRegistry};

#[cfg(feature = "coolprop")]
pub use coolprop::CoolPropBackend;
