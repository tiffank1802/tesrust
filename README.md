# tesrust

An idiomatic Rust port of [TESPy](https://github.com/oemof/tespy) `v0.11.4` (plus `v0.12` sorption components and native ejector models) for steady-state thermodynamic cycle simulation, with pure-Rust IAPWS-IF97 & incompressible fluid backends and an optional FFI backend for [CoolProp](http://www.coolprop.org/).

## Features

- **Components**: `Source`, `Sink`, `CycleCloser`, `Pump`, `Compressor`, `Turbine`, `SteamTurbine`, `TurboCompressor`, `Valve`, `Pipe`, `SimpleHeatExchanger`, `HeatExchanger`, `Condenser`, `Desuperheater`, `NTUHeatExchanger`, `SectionedHeatExchanger`, `MovingBoundaryHeatExchanger`, `ParallelFlowHeatExchanger`, `SolarCollector`, `ParabolicTrough`, `Merge`, `Splitter`, `Separator`, `DropletSeparator`, `Drum`, `EquilibriumSeparator`, `Node`, `PowerBus`/`HeatBus`, `PowerSource`/`PowerSink`, `HeatSource`/`HeatSink`, `Generator`, `Motor`, `CombustionChamber`, `DiabaticCombustionChamber`, `CombustionEngine`, `FuelCell`, `WaterElectrolyzer`, `DisplacementMachine`, `PolynomialCompressor`, `SubsystemInterface`, `Absorber`, `Desorber`, `Ejector` (`HEM 1D`, `Elbel 0D`, `Keenan/Huang 1D`), `UserDefinedEquation`.
- **Connections**: `Connection` (with unit-aware setters `set_p_unit`/`set_t_unit`/`set_h_unit`/`set_m_unit`), `PowerConnection`, `HeatConnection`, `HAConnection` (humid air via `HAPropsSI`), live `Ref` equations (even between unknowns), free fluid mass fractions, and `UserDefinedVariable`.
- **Solver & Mature Ecosystem Crates**: fixed-point presolve, `StructureGraph`, Hopcroft–Karp + `petgraph` Tarjan SCC Dulmage–Mendelsohn block decomposition (`BlockDriver`), variable-scaled Newton with Levenberg–Marquardt rescue (`nalgebra` LU/Cholesky), hybrid analytic + sparse Jacobian solver (`nalgebra-sparse` CSR/COO + `rsparse` CSparse AMD sparse LU via `Network::solve_sparse`), automatic `DesignOffdesignRule` switching, and `Subsystem` composition.
- **Fluid Backends**: pure-Rust `IF97Backend` (IAPWS-IF97 Regions 1, 2 & 4 — full liquid, two-phase & superheated steam cycles), `IncompressibleBackend` (`water`, `MEG-40%`, `MPG-40%`, `TherminolVP1`), `MockFluidBackend`, Pátek–Klomfar (2006) `LiBr–H₂O` sorption VLE, and optional `CoolPropBackend` (`--features coolprop`, including `INCOMP::`/`BICUBIC::`/`TTSE::` prefixes and Dalton ideal-gas mixtures).
- **Analysis, IO & Optimization**: `exerpy`-grade `exergy` analysis (`e_t`, `e_m`, `e_ph`, Szargut `e_ch`, component Fuel/Product `e_f`/`e_p`/`e_d`/`epsilon` including `T < T0`), parameter calibration (`fitting::fit_least_squares`), built-in bounded constrained optimizer (`OptimizationProblem::optimize_bounded`), full 49-class `serde`/`serde_json` & `csv` network IO, `Network::format_results()`/`print_results()`, `thiserror` errors, and SVG/Mermaid/DOT P&ID & FluProDia diagram support.

## Quick start

```toml
[dependencies]
tesrust = "0.2"
# Or with CoolProp FFI (requires libCoolProp at link time):
# tesrust = { version = "0.2", features = ["coolprop"] }
```

Always choose the fluid backend explicitly when creating a `Network`:

| Constructor | Backend | Supported fluids |
|---|---|---|
| `Network::if97()` | `IF97Backend` (pure Rust, IAPWS-IF97 R1/R2/R4) | Water only (`"water"`, `"IF97::Water"`, `"H2O"`) |
| `Network::incompressible()` | `IncompressibleBackend` (pure Rust) | `"water"`, `"MEG-40%"`, `"MPG-40%"`, `"TherminolVP1"` (+ custom) |
| `Network::coolprop()` | `CoolPropBackend` (`--features coolprop`) | Full CoolProp database, `INCOMP::`/`BICUBIC::`/`TTSE::`, mixtures, humid air |
| `Network::mock()` | `MockFluidBackend` (ideal gas — tests only) | `"water"`, `"air"`, `"R134a"`, `"H2O"`, `"H2"`, `"O2"`, `"N2"`, `"CO2"`, `"CH4"` |
| `Network::with_backend(...)` | Any `Box<dyn FluidBackend>` | Backend-dependent |

> `Network::new()` is deprecated in `0.2.0` because it selects the non-physical ideal-gas `MockFluidBackend`. Unsupported fluids return an `Err` on all backends.

```rust
use tesrust::components::{CompId, CompVar, Pump, Sink, Source};
use tesrust::connections::{ConnId, Connection, ConnectionBase};
use tesrust::data::FluidComposition;
use tesrust::solver::{Network, Status};

fn main() {
    // Pure-Rust IAPWS-IF97 water/steam backend (use Network::coolprop() for R134a, air, mixtures, ...)
    let mut nw = Network::if97();
    let src = nw.add_component(Source::new(CompId(0), "src"));
    let snk = nw.add_component(Sink::new(CompId(1), "snk"));
    let pu = nw.add_component(Pump::new(CompId(2), "pump"));

    let mut inc = Connection::new(ConnectionBase::new(
        ConnId(0), "inc", (src, "out1".into()), (pu, "in1".into()),
    ));
    inc.set_m(1.0);
    inc.set_p(100_000.0);
    inc.set_t(293.15);
    inc.base_mut().fluid = FluidComposition::from_map(&[("water".into(), 1.0)]);

    let mut outg = Connection::new(ConnectionBase::new(
        ConnId(1), "outg", (pu, "out1".into()), (snk, "in1".into()),
    ));
    outg.set_p(500_000.0);
    outg.base_mut().fluid = FluidComposition::from_map(&[("water".into(), 1.0)]);

    nw.add_connection(inc);
    nw.add_connection(outg);
    if let Some(pump) = nw.components[2].as_any_mut().downcast_mut::<Pump>() {
        pump.set_eta_s(0.8);
    }

    assert_eq!(nw.solve("design").unwrap(), Status::Success);
    let h_in = nw.connection(ConnId(0)).base().h / 1e3;   // 84.012 kJ/kg
    let h_out = nw.connection(ConnId(1)).base().h / 1e3;  // 84.513 kJ/kg
    let power = nw.components[2].comp_var_value(CompVar::Power); // 500.853 W
    println!("h_in = {h_in:.3} kJ/kg, h_out = {h_out:.3} kJ/kg, P = {power:.3} W");
}
```

## Using CoolProp

Enable the `coolprop` feature and point the linker to `libCoolProp`:

```bash
RUSTFLAGS="-L /path/to/libCoolProp" cargo test --features coolprop
```

## License & Attribution

MIT License — see [LICENSE](LICENSE).
Ported from **TESPy `v0.11.4`** (`github.com/oemof/tespy`), MIT License © Francesco Witte.
