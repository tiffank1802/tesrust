# 08 — Known Issues & Honest Gaps

## 1. Silent No-Op / Compatibility Fields
- **`EjectorModelKind::KeenanHuang1D::gamma`:** field is still accepted in the enum constructor, `Ejector::keenan_huang(...)`, and IO deserialization for backwards compatibility, but it is **ignored** in physics calculations (`gamma: _`). The model now derives `kappa = a^2 / (p * v)` from real-fluid properties at the static mixed state. `validate()` still checks `gamma > 1.0`.
- **`EjectorGeometry` optional fields:** `mix_length_diameter_ratio`, `nozzle_exit_position`, and `diffuser_angle_deg` are stored as `Option<f64>` metadata only; they are not yet validated or used in pressure-drop / mixing-length correlations inside `predict_with_geometry_and_mixing()`.
- **`Ejector::base.params["w"]`:** stays `NaN` during solver iterations unless the caller explicitly invokes `ej.update_w_param(&conns)` because `Component` has no post-solve `calc_parameters(&mut self)` hook.

## 2. Swallowed Errors (`.ok()` / `.ok()?` in `src/components/`)
Raw grep sample of `.ok()` across `src/components/`:
- `src/components/ejector.rs:477,481,664`: `sound_speed_ph(...).ok()` turns sound-speed failures into `None` for diagnostic Mach numbers (does not alter `p_out` in `HemConstantPressure`, though `KeenanHuang1D` propagates `?` for its core `a_mix`).
- `src/components/ejector.rs:1233`: `eval_residual` converts `Result<f64>` to `Option<f64>` via `.ok()` because the `Component::eval_residual` trait signature returns `Option<f64>` rather than `Result<f64>`.
- `src/components/ejector.rs` (`compute_diagnostics`): backend failures when computing `s_gen_per_kg_motive` or `eta_elbel` return `(false, None, None)` / `None` rather than propagating an `Err`.
- Other components (`turbomachinery.rs`, `pump.rs`, `pipe.rs`, `sorption.rs`, `turbine.rs`, `ntu_heat_exchanger.rs`, `compressor.rs`, `nodes.rs`, `combustion.rs`) also use `.ok()` / `.ok()?` to conform to `Component::eval_residual(...) -> Option<f64>`.

## 3. Unvalidated / Incomplete Physics & API Gaps
- **No non-equilibrium / delayed condensation in R718 ejectors:** `HemConstantPressure` uses equilibrium properties (HEM) and emits a warning string `"HEM assumed; non-equilibrium condensation not modeled"`.
- **`FluidBackend::sound_speed_ph`:** uses a finite-difference approximation (`dp = max(1e-3 * p, 1.0)`) along the isentrope rather than a direct analytic/CoolProp `PropsSI("A", ...)` override.
- **`IF97Backend` coverage:** Regions 1, 2, and 4 only; Regions 3 (near-critical/supercritical) and 5 (high-temperature steam) return errors.
- **`predict_with_geometry_and_mixing` coupling:** `mixing_pressure_ratio` is an explicit user input rather than solved from the secondary choking pressure ratio; secondary jet/choking area `a_2y` is computed at `p_mix` via `a_1y` while `g_s` is the HEM maximum flux from `(p_s, h_s)`.
- **No experimental validation in R718 datacenter envelope:** see `09-ejector-benchmarks.md`.
- **Two literature benchmarks ignored:** `literature_benchmark_huang_1999_r141b` and `literature_benchmark_elbel_2008_co2` are `#[ignore]` placeholders pending verified experimental table values.

## 4. Documentation / Formatting / Feature-Gate Issues
- **`cargo doc --no-deps`:** exits `0` but emits **11 rustdoc warnings** (unresolved intra-doc links to `Connection`, `Component`, `Component::equations`, `CompId`, `PowerConnection`, `HeatConnection`, `HAConnection`, and links to private items `AnalyticJacobianRow`, `newton`, `NewtonOutcome`). Full output is in `04-docs.txt`.
- **`cargo fmt --all -- --check`:** **fails** (non-zero exit) due to pre-existing formatting differences across 55 files in `src/`, `examples/`, and `tests/`.
- **`book/src/tutorials/ejector_cycle.md`:** still displays stale `keenan_huang_1d` output (`1.438 bar`) from before Task 4; current `book_examples` output is `1.504 bar` (see `05-examples.txt`).
- **CoolProp FFI tests:** `--features coolprop` was not built/run in this pack (`libCoolProp` not invoked).

## 5. Raw `TODO|FIXME|unimplemented|todo!` grep in `src/`

Command:
```text
$ grep -rn "TODO\|FIXME\|unimplemented\|todo!" src/
exit: 0
```

Output:
```text
src/components/ejector.rs:98:    /// default `0.95` (# TODO: verify source for R718 datacenter envelope).
src/components/ejector.rs:109:            // Šarevski (2016) ch. 3 range: 0.92–0.98 (# TODO: verify source for R718 envelope).
src/components/ejector.rs:1878:    #[ignore = "TODO: verify exact experimental numbers from Huang et al. (1999), Int. J. Refrigeration 22(5), 354-364 (R141b)"]
src/components/ejector.rs:1880:        // TODO: add CoolProp-backed R141b test once exact table rows are verified.
src/components/ejector.rs:1884:    #[ignore = "TODO: verify exact experimental numbers from Elbel & Hrnjak (2008), Int. J. Refrigeration 31(3), 411-422 (CO2)"]
src/components/ejector.rs:1886:        // TODO: add CoolProp-backed CO2 test once exact table rows are verified.
```
