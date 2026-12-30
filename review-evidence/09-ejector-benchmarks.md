# 09 — Ejector Validation & Benchmark Cases

All runs below used **`IF97Backend`** (pure-Rust IAPWS-IF97 Regions 1, 2, 4) on `tesrust` commit `4eb0dddcc970e87fd9548a182b7a2923ee7c189f` (`rustc 1.100.1`, macOS `aarch64-apple-darwin`).

## 1. Worked Example — `docs/ejector_model.md` (Analytical Spec, **NOT experimental**)

- **Test:** `components::ejector::tests::worked_example_r718_120c_5c_matches_spec_and_entropy_generation`
- **Model:** `HemConstantPressure { eta_nozzle: 0.9, eta_mix: 0.95, eta_diffuser: 0.9 }`, default `MixingConfig` (`p_mix / p_s = 1.0`, `u_s = 0.0`)
- **Inputs:** Water (R718), saturated motive `120 °C` (`393.15 K`), saturated suction `5 °C` (`278.15 K`), `w = 0.288`
- **Experimental reference?** **NO** — comparison is against Kevin's analytical 1D HEM spec (`docs/ejector_model.md`, CoolProp/IAPWS-95).

| Quantity | Spec (`docs/ejector_model.md`) | Computed (`IF97Backend`) | Diff / Error % |
|---|---:|---:|---:|
| `u_motive` | `≈ 1141 m/s` | `1140.92 m/s` | `-0.007 %` |
| `x_nozzle_exit` | `≈ 0.817` | `0.8172` | `+0.024 %` |
| `p_out` | `≈ 9600 Pa` (`9.6 kPa`) | `9577.9 Pa` | `-0.230 %` |
| `T_out` | `≈ 87 °C` | `86.69 °C` | `-0.31 °C` (`-0.36 %` rel to °C) |
| `s_gen_per_kg_motive` | not listed | `1090.47 J/(kg_m·K)` | `second_law_ok = true` |

## 2. Diagnostic & Model-Comparison Runs (Same R718 Point, **NO experimental reference**)

Inputs: Water (R718), saturated motive `120 °C`, saturated suction `5 °C`, `w = 0.288`.

| Case | Test | Key Outputs | Experimental Ref? |
|---|---|---|---|
| Superheated steam sound speed | `real_fluid_sound_speed_mach_and_quality_diagnostics` | `a_sup(10 kPa, 550 K) = 575.00 m/s` | NO (property sanity check) |
| `HemConstantPressure` baseline (`p_mix/p_s = 1.00`) | `real_fluid_sound_speed_mach_and_quality_diagnostics` | `M_1 = 3.368`, `rho_1 = 0.00832 kg/m³`, `x_mix = 0.9188`, `rho_mix = 0.00740 kg/m³`, `M_mix = 2.338`, `p_out = 9577.9 Pa` | NO |
| `HemConstantPressure` accelerated suction (`p_mix/p_s = 0.85`, `psi_sec = 0.95`) | `secondary_velocity_and_mixing_pressure_reduce_to_baseline_and_accelerate_suction` | `p_mix = 741.7 Pa`, `u_s = 193.27 m/s`, `u_mix = 892.02 m/s`, `p_out = 11318.1 Pa` (`+18.2 %` vs baseline) | NO |
| `KeenanHuang1D` (`eta_n = 0.9`, `phi_mix = 0.95`, `eta_d = 0.75`) | `keenan_huang_uses_real_fluid_sound_speed_kappa_and_sarevski_diffuser` | `M_mix = 2.338`, `M_4 = 0.462`, `u_m = 1140.92 m/s`, `u_mix = 841.52 m/s`, `p_out = 5365.9 Pa`, `2nd_law = true` | NO |

## 3. Book Example `[EX4]` (Water, `5 bar / 200 °C` motive, `1 bar / 120 °C` suction, `w = 0.40`, **NO experimental reference**)

Raw output from `cargo run --example book_examples` (see `05-examples.txt`):
- `hem_constant_pressure`: `p_out = 1.504 bar`, `lift = 1.50x`, `h_out = 2816.10 kJ/kg`, `2nd_law = true`
- `elbel_0d`: `p_out = 1.846 bar`, `lift = 1.85x`, `h_out = 2816.10 kJ/kg`, `2nd_law = true`
- `keenan_huang_1d`: `p_out = 1.504 bar`, `lift = 1.50x`, `h_out = 2816.10 kJ/kg`, `2nd_law = true`

*(Note: stale `book/src/tutorials/ejector_cycle.md` still shows `1.438 bar` from an earlier run prior to Task 4.)*

## 4. Behavioral / Envelope Checks (**NO experimental reference**)

- `geometry_predictive_mode_reproduces_critical_subcritical_and_breakdown`: **PASS** — verifies `Critical` plateau (`w == w_crit` for two back pressures `< p_crit`), monotonic `Subcritical` decrease in `w`, and `Breakdown` (`w = 0`) for `a_throat = 1e-4 m²`, `a_mix = 1.5e-2 m²` on R718 (`120 °C / 5 °C`).
- `limiting_cases_and_monotonicity_in_w`: **PASS** — strict monotonic decrease of `p_out` over `w ∈ [0.0, 2.0]`, `p_out / p_s < 1.5` at `w = 5.0`, ideal (`1.0`) > lossy (`0.85`), `s_gen >= 0`.
- `r718_datacenter_envelope_10c_35c_all_models`: **PASS** — 90 °C motive / 10 °C suction / `w = 0.25` across all 3 models, `p_s < p_out < p_m`, `second_law_ok = true`, `s_gen >= 0`. **No experimental validation data exists in the consulted literature for the R718 5–15 °C / 25–45 °C datacenter envelope.**

## 5. Experimental Literature Benchmarks (Pending — **NOT fabricated**)

| Test name | Status | Cited source |
|---|---|---|
| `literature_benchmark_huang_1999_r141b` | `#[ignore]` | Huang et al. (1999), *Int. J. Refrigeration* 22(5), 354–364 (R141b) — `TODO: verify exact experimental numbers` |
| `literature_benchmark_elbel_2008_co2` | `#[ignore]` | Elbel & Hrnjak (2008), *Int. J. Refrigeration* 31(3), 411–422 (CO₂) — `TODO: verify exact experimental numbers` |
