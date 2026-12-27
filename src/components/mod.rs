//! Network components.
//!
//! A [`Component`] has ports (fluid inlets/outlets, power/heat connectors)
//! and contributes equations to the network. Each component stores handles to
//! its port connections; the solver asks the component for its equation set
//! (residual, dependents, derivatives) via the [`Component`] trait.
//!
//! Composition over inheritance (DIRECTIVES.md §2): every component embeds a
//! [`ComponentBase`] carrying the common parameter/port bookkeeping, and the
//! finite [`Component`] trait supplies the equation methods.

mod base;
mod basics;
mod compressor;
mod cycle_closer;
mod energy;
mod heat_exchanger;
mod nodes;
mod ntu_heat_exchanger;
mod pipe;
mod pump;
mod sectioned;
mod solar;
mod simple_heat_exchanger;
mod turbine;
mod valve;

pub use base::{Component, ComponentBase, CompId, CompVar, EquationKey};
pub use basics::{Sink, Source};
pub use compressor::Compressor;
pub use cycle_closer::CycleCloser;
pub use energy::{
    EnergyBus, EnergyConverter, Generator, HeatBus, HeatSink, HeatSource, Motor, PowerBus,
    PowerSink, PowerSource,
};
pub use heat_exchanger::{
    Condenser, Desuperheater, HeatExchanger, ParallelFlowHeatExchanger, smoothed_lmtd,
};
pub use nodes::{Drum, DropletSeparator, EquilibriumSeparator, Merge, Node, Separator, Splitter};
pub use ntu_heat_exchanger::NTUHeatExchanger;
pub use pipe::Pipe;
pub use pump::Pump;
pub use sectioned::{lmtd_per_section, MovingBoundaryHeatExchanger, SectionedHeatExchanger};
pub use solar::{ParabolicTrough, SolarCollector, SolarParams};
pub use simple_heat_exchanger::SimpleHeatExchanger;
pub use turbine::Turbine;
pub use valve::Valve;
