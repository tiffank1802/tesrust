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
mod combustion;
mod compressor;
mod cycle_closer;
mod displacementmachinery;
mod ejector;
mod energy;
mod heat_exchanger;
mod nodes;
mod ntu_heat_exchanger;
mod pipe;
mod pump;
mod reactors;
mod sectioned;
mod solar;
mod sorption;
mod simple_heat_exchanger;
mod turbine;
mod turbomachinery;
mod user_defined;
mod valve;

pub use base::{Component, ComponentBase, CompId, CompVar, EquationKey};
pub use basics::{Sink, Source, Subsystem, SubsystemInterface, SubsystemPorts};
pub use combustion::{CombustionChamber, CombustionEngine, DiabaticCombustionChamber};
pub use compressor::Compressor;
pub use cycle_closer::CycleCloser;
pub use displacementmachinery::{
    DisplacementMachine, PolynomialCompressor, PolynomialCompressorWithCooling,
};
pub use ejector::{
    Ejector, EjectorGeometry, EjectorModelKind, EjectorPoint, EjectorRegime, MixingConfig,
};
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
pub use reactors::{FuelCell, WaterElectrolyzer};
pub use sectioned::{lmtd_per_section, MovingBoundaryHeatExchanger, SectionedHeatExchanger};
pub use solar::{ParabolicTrough, SolarCollector, SolarParams};
pub use sorption::{
    libr_h2o_h, libr_h2o_p_sat, libr_h2o_t_sat, libr_h2o_xi_from_pt, Absorber, Desorber,
};
pub use simple_heat_exchanger::SimpleHeatExchanger;
pub use turbine::Turbine;
pub use turbomachinery::{SteamTurbine, TurboCompressor};
pub use user_defined::{ResidualFn, UserDefinedEquation, UserDefinedVariable};
pub use valve::Valve;
