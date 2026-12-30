# 07 — Parity Summary (`PARITY.md` vs `src/components/`)

Reference: TESPy `v0.11.4` (`PARITY.md` §§17–18), plus `v0.12` sorption extensions and native `tesrust` ejector models.

## Environment
- `rustc 1.100.1 (20ddd0171 2026-11-25)`
- `cargo 1.100.1 (3acc79c0c 2026-11-05)`
- macOS (`aarch64-apple-darwin`)

## 1. Component & Connection Inventory

All 47 component classes listed in `PARITY.md` §18 (plus `v0.12` sorption and native ejector) are present in `src/components/` and `src/connections/`:

- **Phase 1 (core):** `Source`, `Sink`, `CycleCloser`, `Connection`, `PowerConnection`, `HeatConnection`, `Pump`, `Compressor`, `Turbine`, `Valve`, `Pipe`, `SimpleHeatExchanger` — **all implemented**.
- **Phase 2 (HX, nodes, buses):** `HeatExchanger`, `Condenser`, `Desuperheater`, `NTUHeatExchanger`, `SectionedHeatExchanger`, `MovingBoundaryHeatExchanger`, `ParallelFlowHeatExchanger`, `ParabolicTrough`, `SolarCollector`, `Merge`, `Node`, `Splitter`, `Separator`, `DropletSeparator`, `Drum`, `EquilibriumSeparator`, `PowerBus`, `PowerSink`, `PowerSource`, `HeatBus`, `HeatSink`, `HeatSource`, `Generator`, `Motor` — **all implemented**.
- **Phase 3 (combustion, reactors, displacement, subsystems, humid air):** `CombustionChamber`, `DiabaticCombustionChamber`, `CombustionEngine`, `FuelCell`, `WaterElectrolyzer`, `PolynomialCompressor`, `PolynomialCompressorWithCooling`, `DisplacementMachine`, `SteamTurbine`, `TurboCompressor`, `Subsystem`, `SubsystemInterface`, `HAConnection` — **all implemented**.
- **Extensions beyond TESPy `v0.11.4`:** `Absorber`, `Desorber` (`LiBr–H₂O` sorption VLE), `Ejector` (`HemConstantPressure`, `Elbel0D`, `KeenanHuang1D`, plus `EjectorGeometry` predictive mode and `MixingConfig`).

### Missing / Not Tested Without `--features coolprop`
- `parity_report` example prints `Run with: cargo run --example parity_report --features coolprop` when run without `coolprop` (no CoolProp parity numbers executed in this default-feature pack).
- `tests/coolprop_networks.rs` runs **16 tests** under default features (pure-Rust backends); CoolProp-specific FFI tests are feature-gated behind `--features coolprop` and were **not** run in this pack.

## 2. Known Divergences from TESPy `v0.11.4`

- **Pure-Rust default fluid backend:** `IF97Backend` (IAPWS-IF97 Regions 1, 2, 4 — no Regions 3 or 5) is used by default instead of CoolProp (IAPWS-95). Pump power parity test in `tests/coolprop_networks.rs:648` allows `rtol = 1e-4` between IF97 and CoolProp.
- **No `calc_parameters(&mut self)` hook on `Component` trait:** `Ejector::update_w_param()` must be invoked explicitly by callers to sync `base.params["w"]`.
- **`Ejector` component:** not present in TESPy `v0.11.4` (native `tesrust` extension).
- **Book tutorial `[EX4]` output drift:** `book/src/tutorials/ejector_cycle.md` still quotes `keenan_huang_1d | p_out = 1.438 bar` from an earlier `CoolProp v8.1.0` run before Task 4 updated `KeenanHuang1D` to use real-fluid sound speed, `kappa = a^2 / (p * v)`, and the Šarevski `eta_d` enthalpy-recovery diffuser (now `1.504 bar` under `book_examples`).

## 3. Tolerances Used in Parity & Integration Tests

From `PARITY.md` §17 and `tests/coolprop_networks.rs` / `examples/sweep_bench.rs`:

| Check | Tolerance | Location |
|---|---|---|
| Phase 1 reference VC design/offdesign target | `1e-6` relative | `PARITY.md` §17 |
| Pressures / mass flows in `coolprop_networks.rs` | `1e-6` to `1e-3` abs | `tests/coolprop_networks.rs:140,195,288-289,512-515` |
| Characteristic lines / maps | `1e-12` abs | `tests/coolprop_networks.rs:298-305` |
| HX residuals | `1e-6` abs | `tests/coolprop_networks.rs:376` |
| Energy balance residual | `1e-3` abs | `tests/coolprop_networks.rs:461` |
| IF97 vs CoolProp pump power | `1e-4` relative | `tests/coolprop_networks.rs:648` |
| Parallel warm vs sequential cold sweep | `1.45e-14` / `1.22e-14` max rel diff | `examples/sweep_bench.rs` (observed) |
| Worked example R718 ejector (`120 °C / 5 °C / w = 0.288`) | `1%` rel (`u_m`, `p_out`), `0.01` (`x_1`), `2 K` (`T_out`) | `src/components/ejector.rs` |
