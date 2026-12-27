//! Network connections.
//!
//! A [`Connection`] links a component's outlet port to another component's
//! inlet port. It carries the stream state: mass flow `m`, pressure `p`,
//! specific enthalpy `h` (the primary unknowns) and the fluid composition.
//! Derived properties (temperature, entropy, specific volume, …) are computed
//! from `(p, h, fluid)` via the fluid backend.
//!
//! TESPy's `Connection` also stores the component/port it originates from and
//! the one it targets; the Rust port keeps those as [`CompId`] handles plus
//! port-name strings (the port graph is resolved during topology checking).

mod base;
mod humidair;
mod power_connection;

pub use base::{ConnId, Connection, ConnectionBase, Spec};
pub use humidair::HAConnection;
pub use power_connection::{HeatConnection, PowerConnection, PowerConnCore, Ref};
