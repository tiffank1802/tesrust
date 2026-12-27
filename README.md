# tesrust

A zero-dependency Rust port of [TESPy](https://github.com/oemof/tespy) `v0.11.4` for steady-state thermodynamic cycle simulation, with an optional FFI backend for [CoolProp](http://www.coolprop.org/).

## Features

- **Components**: `Source`, `Sink`, `CycleCloser`, `Pump`, `Compressor`, `Turbine`, `SteamTurbine`, `TurboCompressor`, `Valve`, `Pipe`, `SimpleHeatExchanger`, `HeatExchanger`, `Condenser`, `Desuperheater`, `NTUHeatExchanger`, `SectionedHeatExchanger`, `MovingBoundaryHeatExchanger`, `ParallelFlowHeatExchanger`, `SolarCollector`, `ParabolicTrough`, `Merge`, `Splitter`, `Separator`, `DropletSeparator`, `Drum`, `EquilibriumSeparator`, `Node`, `PowerBus`/`HeatBus`, `Generator`, `Motor`, `CombustionChamber`, `DiabaticCombustionChamber`, `CombustionEngine`, `FuelCell`, `WaterElectrolyzer`, `DisplacementMachine`, `PolynomialCompressor`, `SubsystemInterface`.
- **Connections**: `Connection`, `PowerConnection`, `HeatConnection`, `HAConnection` (humid air), `Ref` (design/offdesign).
- **Solver**: fixed-point presolve propagation, `StructureGraph`, Dulmage–Mendelsohn block decomposition, damped Newton solver with line search.
- **Fluid backends**: built-in `MockFluidBackend` (zero external dependencies) and optional `CoolPropBackend` (`--features coolprop`).
- **IO & Optimization**: JSON/CSV network export & round-trip import, schema generation, and `OptimizationProblem`.

## Quick start

```toml
[dependencies]
tesrust = "0.1"
# Or with CoolProp FFI (requires libCoolProp at link time):
# tesrust = { version = "0.1", features = ["coolprop"] }
```

```rust
use tesrust::components::{CompId, Pump, Sink, Source};
use tesrust::connections::{ConnId, Connection, ConnectionBase};
use tesrust::data::FluidComposition;
use tesrust::solver::{Network, Status};

fn main() {
    let mut nw = Network::new();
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
