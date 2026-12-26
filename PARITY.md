# tesrust — Parity Inventory

**Status:** Phase 0 (audit). This document enumerates every behaviour of
TESPy `v0.11.4` that the Rust port must reproduce, organised by phase. It is the
acceptance checklist for each phase.

**Reference:** `github.com/oemof/tespy`, tag `v0.11.4`
(commit `75c5edf830edb1254996a2fc113a1376fe3636b3`), MIT licence © Francesco
Witte. The reference is cloned at `/home/user/tespy-reference` and installed in
the sandbox (`tespy 0.11.4`, CoolProp 8.1.0).

Conventions used below:

- **Ports** are listed as `in1, in2, …` / `out1, out2, …` / `power` / `heat`.
- **Parameters** are the `dc_*` containers returned by `get_parameters()`.
- **Equations** are listed by their key (the name used in
  `get_mandatory_constraints()` / `get_parameters()`), with the residual in
  maths form. A parameter is an equation only when `is_set` (design or
  offdesign) or `is_var`.
- `pr` = pressure ratio `p_out/p_in`, `dp` = pressure difference `p_in - p_out`.
- `eta_s` = isentropic efficiency, `eta` = (incompressible) efficiency.
- `UA` = heat-transfer coefficient × area, `Q` = heat flow, `P` = power.
- `ttd_u`/`ttd_l`/`ttd_min` = upper/lower/minimum terminal temperature
  difference; `lmtd` = logarithmic mean temperature difference.
- `zeta_d4` = `ζ/D⁴` loss coefficient; `Kv` = valve flow coefficient.

---

## 1. Connections

### 1.1 `Connection`

Variables (solver unknowns or specifications): `m`, `p`, `h`, `fluid`.
Derived (computed in postprocessing): `T`, `v`, `x`, `vol`, `s`, `T_bubble`,
`T_dew`, `td_dew`, `td_bubble`.
References: `m_ref`, `p_ref`, `h_ref`, `T_ref`, `v_ref`.

**Parameter containers**

| Parameter | Container | Quantity | Notes |
|---|---|---|---|
| `m` | `dc_prop` | mass_flow | |
| `p` | `dc_prop` | pressure | |
| `h` | `dc_prop` | enthalpy | |
| `T` | `dc_prop` (func) | temperature | `T_func`/`T_dependents`, num_eq=1 |
| `v` | `dc_prop` (func) | volumetric_flow | `v_func`/`v_dependents`, num_eq=1 |
| `x` | `dc_prop` (func) | ratio | quality, num_eq=1 |
| `td_dew` | `dc_prop` | temperature difference | |
| `td_bubble` | `dc_prop` | temperature difference | |
| `T_bubble` | `dc_prop` | temperature | |
| `T_dew` | `dc_prop` | temperature | |
| `vol` | `dc_prop` | specific_volume | output only |
| `s` | `dc_prop` | entropy | |
| `fluid` | `dc_flu` | — | composition vector |
| `fluid_balance` | `dc_prop` | — | fluid mass-fraction balance residual |

**Equations (on `Connection`)**

| Key | Residual |
|---|---|
| `T_func` | `0 = T_mix_ph(p, h) - T` |
| `v_func` | `0 = v_mix_ph(p, h) - v` |
| `x_func` | `0 = x_mix_ph(p, h) - x` |
| `td_dew_func` | `0 = td_dew - (T_dew(p) - T)` |
| `td_bubble_func` | `0 = td_bubble - (T - T_bubble(p))` |
| `fluid_balance` | `0 = Σ_i m_i·x_fluid,i` (per fluid, over all connections at a component) |

**`_presolve` determination rules** — given the solver unknowns `(m, p, h)`
and which of `T, v, x, td_dew, td_bubble` are set, determine the missing `h`:

| Set | `h` from |
|---|---|
| `T` | `h_mix_pT(p, T)` |
| `v` | invert `v_mix_ph(p, h) = v` in `h` (Newton) |
| `x` | `h_mix_pQ(p, x)` |
| `td_dew` | `h` at `T = T_dew(p) + td_dew` |
| `td_bubble` | `h` at `T = T_bubble(p) - td_bubble` |
| none | `h` remains an unknown |

Special cases: `td_dew`/`td_bubble` reduce to `T` for incompressible fluids;
`x` is only valid in the two-phase region.

**`Ref`** — `m_ref`, `p_ref`, `h_ref`, `T_ref`, `v_ref`; each can be set
directly (`value`) or as a factor off the design value (`factor`).

### 1.2 `PowerConnection`

Single variable `E` (energy flow, `quantity="power"`). No fluid. Used by
`Generator`/`Motor`/`PowerBus`/`PowerSink`/`PowerSource` and the `power` port
of turbomachinery.

### 1.3 `HeatConnection`

Subclass of `PowerConnection`; `E` with `quantity="heat"`, `d=1e-4`. Used by
`HeatBus`/`HeatSink`/`HeatSource` and the `heat` port of
`SimpleHeatExchanger`/solar collectors.

### 1.4 `HAConnection`

Humid-air connection. Variables: `m` (dry air), `p`, `h` (dry-air specific
enthalpy), `w` (humidity ratio, water per dry air), `fluid`, plus `mHA`
(humid-air mass flow), `mH2O` (free water). Derived: `T`, `v`, `vol`, `s`,
`r` (relative humidity). Uses the `humidair` mixing rule backed by CoolProp's
`HAPropsSI`. The connection's `T_func`/`v_func`/`w` functions dispatch to the
humid-air mixing rule, not the standard one.

---

## 2. Component base (`components/component.py`)

All components inherit from `Component`. The base provides:

**Port accessors** (static, overridable): `inlets()`, `outlets()`,
`powerinlets()`, `poweroutlets()`, `heatinlets()`, `heatoutlets()`. Derived
counts: `num_i`, `num_o`, `num_power_i`, `num_power_o`, `num_heat_i`,
`num_heat_o`. `all_inlets` = `inl + power_inl + heat_inl`; `all_outlets` =
`outl + power_outl + heat_outl`.

**`_validate_connections()`** — raises `TESPyNetworkError` if the number of
attached connections does not match the declared port count.

**`get_mandatory_constraints()`** (base) —

| Key | Structure matrix | num_eq_sets | func_params |
|---|---|---|---|
| `mass_flow_constraints` | `variable_equality_structure_matrix` | `num_i` | `{variable: "m"}` |
| `fluid_constraints` | `variable_equality_structure_matrix` | `num_i` | `{variable: "fluid"}` |

**`get_bypass_constraints()`** (base) — same two keys.

**Structure-matrix helpers**

| Method | Equation |
|---|---|
| `pr_structure_matrix(k, pr, inconn, outconn)` | `p_in·pr = p_out` → row `pr` on `p_in`, `-1` on `p_out` |
| `dp_structure_matrix(k, dp, inconn, outconn)` | `p_in - dp = p_out` → row `1` on `p_in`, `-1` on `p_out`, RHS `dp` |
| `variable_equality_structure_matrix(k, variable)` | `var_in,i = var_out,i` for each inlet/outlet pair |

**Residual helpers**

| Method | Equation |
|---|---|
| `zeta_d4_func(zeta, inconn, outconn)` | `0 = p_in - p_out - (ζ/D⁴)·8·|m_in|·m_in·(v_in+v_out)/2 / π²` |
| `_calc_zeta_d4` | `ζ/D⁴ = Δp·π² / (4·m²·(v_in+v_out))` (0 if `|m| ≤ 1e-4`) |
| `zeta_d4_dependents` | `[m_in, p_in, h_in, p_out, h_out]` |
| `_calc_pr` / `_calc_dp` | `p_out/p_in`, `p_in - p_out` |
| `get_char_expr(param, type, inconn, outconn)` | `rel`: `m/m_design`, `v/v_design`, `pr/pr_design`; `abs`: raw values |

**Starting-value hooks** (base defaults)

| Hook | Default |
|---|---|
| `initial_state(port)` | `None` |
| `initial_affine_edges()` | single-in/single-out: `[(p_in, p_out, 0.99, 0), (h_in, h_out, 1.0, 0)]` |
| `initial_temperature_edges()` | single-in/single-out: `[(in, out, 0.0, 1.0)]` |
| `initial_dh_guess()` | `0` (overridden by turbomachinery) |
| `separate_flat_enthalpy_starts(seeded)` | returns 0 |
| `initialise_source(c, key)` | `0` |
| `initialise_target(c, key)` | `0` |
| `_flow_presolve_ignored_rows()` | `[]` |

**Post-processing**

- `calc_parameters()` — calls each `dc_cp.calc` callback in topological order
  (`_topological_sort` by `calc_deps`). Two patterns: **A** solver-variable
  only (may be called during iteration); **B** derived properties (only in
  postprocessing).
- `calc_results(units)` — runs `calc_parameters`, `check_parameter_bounds`,
  converts results to display units, and checks fixed-input parameters match
  (`np.isclose(result, val, 1e-3, 1e-3)`). Returns `(no_limit_violated,
  specifications_matched)`.
- `check_parameter_bounds()` — relative tolerance `LIMIT_RTOL` (1e-6) times
  the parameter magnitude (or `limit_scale` reference); snaps to bounds within
  tolerance, warns outside.
- `collect_results()` — `pd.Series` of `dc_cp` results (`val` + `_unit`).

**`_preprocess(row_idx)`** and **`_prepare_for_solver(system_dependencies,
eq_counter)`** — see `ARCHITECTURE.md` §4.3. `_setup_user_imposed_constraints`
handles parameter specs, characteristic defaults (loads `CharLine`/`CharMap`
defaults by class name + parameter name), group-specification logic, and
structure-matrix rows for parameters that use one.

**`port_schema()`** — returns `{inlets, outlets, powerinlets, poweroutlets,
heatinlets, heatoutlets}` with `{"type": "fixed", "ports": [...]}` or
`{"type": "variable", "parameter", "pattern", "min"}` for dynamic ports.

**`_get_parameter_aliases()`** — deprecated parameter aliases (e.g. `kA → UA`,
`zeta → zeta_d4` on `SimpleHeatExchanger`); warns and copies `is_set`/
`design` to the new name.

---

## 3. Turbomachinery (`components/turbomachinery/`)

### 3.1 `Turbomachine` (base)

Ports: `in1`, `out1`. Provides `energy_balance_func` (shared),
`_initial_affine_edges`, `_initial_temperature_edges`, `_initial_dh_guess`,
`_adjust_to_property_limits`, `entropy_balance`.

**`energy_balance_func`**
```
0 = m_in·(h_out - h_in) + (P or Q, sign-dependent)
```
For machines with a `power` port the sign differs by machine type (see
compressor/turbine). `energy_balance_dependents` = `[m_in, h_in, h_out, …]`.

**Isentropic helper** — the `eta_s` equations use TESPy's `isentropic(p_in,
h_in, p_out, fluid, mixing_rule, T0, T0_out)` which returns `h_out,s`.

### 3.2 `Compressor`

Ports: `in1`, `out1`, `power` (in).

**Parameters**

| Parameter | Container | Bounds | Equation / note |
|---|---|---|---|
| `P` | `dc_cp` | `min=0` | `P_func`: `0 = P - m_in·(h_out - h_in)` (P is the power input) |
| `pr` | `dc_cp` | `min=1` | structure matrix `pr_structure_matrix` |
| `dp` | `dc_cp` | `max=0` | structure matrix `dp_structure_matrix` |
| `eta_s` | `dc_cp` | `[0,1]` | `eta_s_func` |
| `eta_s_char` | `dc_cc` | — | `eta_s_char_func`, param `v` (or `m`) |
| `igva` | `dc_cp` | `[-90, 90]`, deg | inlet guide vane angle, `_allows_var` |

**Equations**

| Key | Residual |
|---|---|
| `P_func` | `0 = P - m_in·(h_out - h_in)` |
| `eta_s_func` | `0 = -(h_out - h_in)·η_s + (h_out,s - h_in)` |
| `eta_s_char_func` | `0 = (h_out - h_in)·η_s,design·f(expr) - (h_out,s - h_in)` |
| `energy_connector_balance_func` | `0 = Ẽ_in - m_in·(h_out - h_in)` |

`eta_s_dependents` = `[p_in, h_in, p_out, h_out]`. `energy_connector_balance`
is added to `get_mandatory_constraints()` only when a `power` port is
attached.

**`initial_state`**: `{"phase": "gas"}` on `in1`.
**`_initial_dh_guess`**: from the volume flow (see `Pump` for the pattern).

### 3.3 `Pump`

Ports: `in1`, `out1`, `power` (in).

**Parameters**

| Parameter | Container | Bounds | Equation / note |
|---|---|---|---|
| `P` | `dc_cp` | `min=0` | `P_func` |
| `pr` | `dc_cp` | `min=1` | structure matrix |
| `dp` | `dc_cp` | `max=0` | structure matrix |
| `eta` | `dc_cp` | `[0, 1.01]` | `eta_func`: `0 = m·(h_out - h_in)·η - m·v·Δp` (specific incompressible flow work) |
| `eta_s` | `dc_cp` | `[0,1]` | `eta_s_func` (same form as compressor) |
| `eta_s_char` | `dc_cc` | — | `eta_s_char_func`, param `v` |
| `flow_char` | `dc_cc` | — | `flow_char_func`: `0 = p_in - p_out - f(v)` (pressure-rise-over-volumetric-flow line) |
| `frequency` | `dc_cp` | `[0, 10000]` | `_allows_var`, quantity `frequency` |
| `eta_flow_map` | `dc_cm` | — | 2-D map: efficiency over (volumetric flow, frequency) |
| `eta_flow_group` | `dc_gcp` | — | `eta_flow_frequency_group_func` |
| `head_flow_map` | `dc_cm` | — | 2-D map: hydraulic head over (volumetric flow, frequency) |
| `head_flow_map_group` | `dc_gcp` | — | `head_flow_frequency_group_func` |
| `head` | `dc_cp` | `[0, 10000]` | `hydraulic_head_func`: `0 = head - (h_out - h_in)/g` |

**Characteristic units** (`_characteristic_units`): `flow_char` x=`m3/s`,
y=`Pa`; `eta_flow_map`/`head_flow_map` x=`1/s`, y=`m3/s`, z=`m`.

**`_preprocess`** special-case: if `frequency` is a variable and
`head_flow_map` is set, clamp the initial frequency to the midpoint of the
map's x-range to avoid evaluating outside the map on the first iteration.

**`initial_state`**: `{"phase": "liquid"}` on `in1`.
**`_initial_dh_guess`**: `dh = v·Δp / η_guess` (uses `_initial_pr_guess = 10`
if the outlet pressure is unknown, `_initial_dh_fallback = 1e3`).

### 3.4 `Turbine`

Ports: `in1`, `out1`, `power` (out).

**Parameters**

| Parameter | Container | Bounds | Equation / note |
|---|---|---|---|
| `P` | `dc_cp` | `max=0` | `P_func`: `0 = P + m_in·(h_out - h_in)` (P is the power output, negative convention) |
| `pr` | `dc_cp` | `[0, 1]` | structure matrix |
| `dp` | `dc_cp` | `min=0` | structure matrix |
| `eta_s` | `dc_cp` | `[0,1]` | `eta_s_func`: `0 = -(h_out - h_in) + (h_out,s - h_in)·η_s` |
| `eta_s_char` | `dc_cc` | — | `eta_s_char_func`, param `m` |
| `cone` | `dc_simple` (bool) | — | `cone_func`: Stodola cone law for offdesign |

**`energy_connector_balance_func`**: `0 = Ẽ_out + m_in·(h_out - h_in)`.
**`initial_state`**: `{"phase": "gas"}` on `in1` (outlet may be wet).
**`_p_in_adj = 1/0.9`, `_p_out_adj = 0.9`, `_initial_pr_guess = 0.25`,
`_initial_dh_fallback = -2e5`.**

### 3.5 `SteamTurbine`

Extends `Turbine` with the **Baumann wetness rule** for steam.

**Parameters**

| Parameter | Container | Bounds | Equation / note |
|---|---|---|---|
| (inherits all `Turbine` params) | | | |
| `alpha` | `dc_cp` | `[0.4, 2.5]` | Baumann wetness influence factor |
| `eta_s_dry` | `dc_cp` | `[0, 1]` | isentropic efficiency of dry expansion |
| `eta_s_dry_group` | `dc_gcp` | — | `eta_s_wet_func`, elements `["alpha", "eta_s_dry"]` |

**`eta_s_wet_func`** — the Baumann rule modifies the isentropic efficiency for
wet expansion:
```
eta_s,wet = eta_s,dry - alpha * (1 - x_out)
```
(`x_out` is the outlet quality; the exact coefficient form follows TESPy's
`eta_s_wet_func`.) `_preprocess` restricts `SteamTurbine` to pure fluids and
warns if the fluid is not water.

### 3.6 `TurboCompressor`

Extends `Compressor`. **Replaces** the `eta_s_char` line characteristic with
two 2-D **maps** (not lines):

| Parameter | Container | Equation / note |
|---|---|---|
| `igva` | `dc_cp` | inlet guide vane angle, `[-90, 90]` deg, `_allows_var` |
| `char_map_eta_s` | `dc_cm` | 2-D map: efficiency over (non-dimensional mass flow, speed line) |
| `char_map_eta_s_group` | `dc_gcp` | `char_map_eta_s_func`, elements `["char_map_eta_s", "igva"]` |
| `char_map_pr` | `dc_cm` | 2-D map: pressure ratio over (non-dimensional mass flow, speed line) |
| `char_map_pr_group` | `dc_gcp` | `char_map_pr_func`, elements `["char_map_pr", "igva"]` |

`eta_s_char` is **deleted** from the parameter set (`del parameters["eta_s_char"]`).
The default map data is in `char_maps.json` (2 entries). Both map functions
share `char_map_dependents`.

---

## 4. Piping (`components/piping/`)

### 4.1 `Pipe`

Ports: `in1`, `out1`.

**Parameters**

| Parameter | Container | Equation / note |
|---|---|---|
| `Q` | `dc_cp` | `energy_balance_func`: `0 = m_in·(h_out - h_in) - Q` |
| `pr` | `dc_cp` | structure matrix |
| `dp` | `dc_cp` | structure matrix |
| `zeta_d4` | `dc_cp` | `zeta_d4_func` |
| `D` | `dc_cp` | diameter, quantity `length` |
| `L` | `dc_cp` | length, quantity `length` |
| `ks` | `dc_cp` | roughness, quantity `length` |
| `ks_HW` | `dc_cp` | Hazen–Williams roughness |
| `UA` | `dc_cp` | `UA_func` |
| `lmtd` | `dc_cp` | `lmtd_func` |
| `UA_char` | `dc_cc` | `UA_char_func` |
| `Tamb` | `dc_cp` | ambient temperature |
| `dissipative` | `dc_simple` (bool) | dissipates heat to ambient |
| `darcy_group` | `dc_gcp` | `darcy_func` group |
| `hw_group` | `dc_gcp` | `hazen_williams_func` group |
| `insulation_*` | `dc_cp` | insulation parameters |
| `pipe_thickness` | `dc_cp` | |
| `flow_speed` | `dc_cp` | |

**Equations**

| Key | Residual |
|---|---|
| `energy_balance_func` | `0 = m_in·(h_out - h_in) - Q` |
| `darcy_func` | `0 = p_in - p_out - 8·|m|·m·(v_in+v_out)/2·L·λ(Re, ks, D) / (π²·D⁵)`, `Re = 4|m|/(π·D·(η_in+η_out)/2)` |
| `hazen_williams_func` | `0 = copysign(p_in - p_out, m) - 10.67·|m|^1.852·L·g·((v_in+v_out)/2)^0.852 / (ks_HW^1.852·D^4.871)` |
| `UA_func` | `0 = Q - UA·lmtd(T_in, T_out, T_amb)` (single-side LMTD vs. ambient) |

`darcy_func` uses the McAdams viscosity in the two-phase region (homogeneous
equilibrium model). If `|m| < 1e-4`, the residual reduces to `p_in - p_out`.

### 4.2 `Valve`

Ports: `in1`, `out1`.

**Parameters**

| Parameter | Container | Equation / note |
|---|---|---|
| `pr` | `dc_cp` | structure matrix |
| `dp` | `dc_cp` | structure matrix |
| `zeta_d4` | `dc_cp` | `zeta_d4_func` |
| `zeta` | `dc_cp` | alias of `zeta_d4` |
| `dp_char` | `dc_cc` | `dp_char_func`: `0 = p_in - p_out - f(expr)` |
| `Kv` | `dc_cp` | `Kv_func` |
| `Kv_char` | `dc_cc` | `Kv_char_func` |
| `opening` | `dc_cp` | valve opening, `_allows_var` |
| `Kv_analytical` | `dc_simple` | `Kv_char_analytical_func`: `Kv = method(opening, *params)` |

**Equations**

| Key | Residual |
|---|---|
| `Kv_func` | `0 = Kv²·Δp/100 - v·(m·3600)²` (SI-adjusted: `Δp` in Pa, `v` specific volume) |
| `Kv_char_func` | same, with `Kv = f(opening)` from a `CharLine` |
| `Kv_char_analytical_func` | same, with `Kv = method(opening, *params)` |
| `dp_char_func` | `0 = p_in - p_out - f(expr)` |

`_calc_Kv` (postprocessing): `Kv = v·3600·√(100/(v·Δp))` for single-fluid
liquid; `nan` otherwise.

---

## 5. Heat exchangers (`components/heat_exchangers/`)

### 5.1 `HeatExchanger` base

Ports: `in1`, `in2`, `out1`, `out2` (hot side 1, cold side 2 by convention).

**Mandatory constraints**

| Key | Residual |
|---|---|
| `energy_balance_constraints` | `0 = m_in1·(h_out1 - h_in1) + m_in2·(h_out2 - h_in2)` |

**Bypass constraints** — `mass_flow_constraints`, `pressure_constraints`,
`enthalpy_constraints`, `fluid_constraints`, each with
`variable_equality_structure_matrix` and `num_eq_sets = num_i`.

**Helper equations/calcs**

| Method | Equation |
|---|---|
| `energy_balance_hot_func` | `0 = m_in1·(h_out1 - h_in1) - Q` |
| `_calc_Q` | `m_in1·(h_out1 - h_in1)` |
| `_calc_ttd_u` | `T_in1 - T_out2` |
| `_calc_ttd_l` | `T_out1 - T_in2` |
| `_calc_ttd_min` | `min(ttd_u, ttd_l)` |
| `_calc_lmtd_from_ttd` | `(ttd_l - ttd_u)/ln(ttd_l/ttd_u)`; `nan` if either ≤ 0 or equal to 0; `ttd_l` if equal |
| `_calc_UA` | `-Q / lmtd_from_ttd` |
| `_calc_lmtd` | `|Q| / UA` (nan if `UA = 0`) |
| `_calc_eff_hot/cold/max` | `Δh / Δh_max`; `nan` if out of bounds |
| `calculate_lmtd` | `smoothed_lmtd(T_in1 - T_out2, T_out1 - T_in2)` |

**`smoothed_lmtd(td_a, td_b)`** — continuous LMTD:
- both `> eps`: standard LMTD (or mean if equal to 6 dp);
- one `> eps`: `(td - eps)/(ln(td/eps)·(1 - ξ·(other - eps)))`;
- neither: `eps/((1 - ξ·(td_a - eps))·(1 - ξ·(td_b - eps)))`.
`eps = _LMTD_SMOOTHING_EPS`, `xi = _LMTD_SMOOTHING_XI` (lower than Quoilin's
1 K / 1e4).

### 5.2 `HeatExchanger`

Parameters: `Q`, `UA`, `ttd_u`, `ttd_l`, `ttd_min`, `pr1`, `pr2`, `dp1`,
`dp2`, `zeta1_d4`, `zeta2_d4`, `UA_char1`, `UA_char2`, `UA_char`,
`eff_hot`, `eff_cold`, `eff_max`. Result attributes include `sections`,
`lmtd`.

**Equations**

| Key | Residual |
|---|---|
| `UA_func` | `0 = m_in1·(h_out1 - h_in1) + UA·lmtd` |
| `UA_char_func` | `0 = Q + UA_design·f_UA·lmtd`, `f_UA = 2/(1/f_UA1 + 1/f_UA2)` |
| `ttd_u_func` | `0 = ttd_u - T_in1 + T_out2` |
| `ttd_l_func` | `0 = ttd_l - T_out1 + T_in2` |
| `ttd_min_func` | `0 = ttd_min - min(ttd_l, ttd_u)` |
| `eff_hot/cold/max_func` | `0 = eff - Δh/Δh_max` |

`UA_dependents` = all 8 `(m, p, h)` of both sides; `UA_char_dependents` adds
`m_in2`.

### 5.3 `Condenser`

Extends `HeatExchanger` with `subcooling` (and the associated
`subcooling_func`/`_calc_subcooling`). Otherwise identical.

### 5.4 `Desuperheater`

A `HeatExchanger` variant that desuperheats the hot side without condensing it.
Inherits all `HeatExchanger` parameters and equations, and adds:

| Key | Residual |
|---|---|
| `saturated_gas_func` | forces the hot-side outlet to saturated vapour: `0 = h_mix_pQ(p_out, 1) - h_out` |

This is the desuperheater-specific equation that replaces the condensation
behaviour of a `Condenser`.

### 5.5 `SimpleHeatExchanger`

Ports: `in1`, `out1` (single fluid side), plus optional `power`/`heat`
connectors. Auto-detects connector side (inlet vs. outlet) — no declaration
needed.

**Parameter aliases**: `kA → UA`, `kA_char → UA_char`, `kA_group → UA_group`,
`kA_char_group → UA_char_group`, `zeta → zeta_d4`.

**Parameters**: same core as `Pipe` (`Q`, `pr`, `dp`, `zeta_d4`, `D`, `L`,
`ks`, `ks_HW`, `UA`, `lmtd`, `UA_char`, `Tamb`, `dissipative`, `darcy_group`,
`hw_group`) plus `insulation_*`, `pipe_thickness`, `flow_speed`, and
`UA_group`/`UA_char_group`.

**Equations** — same as `Pipe` (`energy_balance_func`, `darcy_func`,
`hazen_williams_func`, `UA_func`), plus:

| Key | Residual |
|---|---|
| `energy_connector_balance_func` | `0 = ±Ẽ + m_in·(h_out - h_in)` (sign by connector side) |

**`_calc_UA`**: single-side LMTD against `Tamb`:
`UA = |Q| / lmtd(T_in - T_amb, T_out - T_amb)`, `nan` if `Tamb` not set or the
two ΔT have opposite signs.

### 5.6 `NTUHeatExchanger`

Extends the heat-exchanger base with the effectiveness–NTU method.

**Parameters**: `Q`, `UA`, `NTU`, `eps`, `C_r`, `flow_arrangement`,
`num_shell_passes`.

**Equations**

| Key | Residual |
|---|---|
| `UA_func` | `0 = Q + ε·C_min·(T_in1 - T_in2)`, `ε = f(NTU = UA/C_min, C_r)` |
| `NTU_func` | same with `UA = NTU·C_min` |
| `eps_func` | same with `ε` specified |

`_ntu_residual(UA/NTU/eps)` resolves the arrangement (counterflow, parallel,
shell-and-tube by `num_shell_passes`) and computes `ε` from NTU and `C_r`.
`C_min`/`C_max` from the two sides' `m·cp`; `C_r = C_min/C_max`.

### 5.7 `SectionedHeatExchanger`

Heat exchanger split into `num_sections` along the flow, each with its own
LMTD and UA. Additional parameters: `num_sections`, `UA_cecchinato`,
`td_pinch`, `phase_*`/`area_*`/`alpha*` per-section parameters,
`re_exp_hot`, `re_exp_cold`, `alpha_ratio`, `area_ratio`, `R_cond`,
`refrigerant_index`, `re_exp_r`, `re_exp_sf` (legacy).

**Equations**

| Key | Residual |
|---|---|
| `UA_func` | `0 = UA - Σ_i UA_i`, `UA_i = Q_i / lmtd_i` |
| `UA_char_func` | `0 = UA_design·f_UA - Σ UA_i` (same `f_UA = 2/(1/f1 + 1/f2)`) |
| `UA_cecchinato_func` | `0 = UA_design·f_UA - Σ UA_i` with Cecchinato part-load factor |
| `UA_cecchinato_legacy_func` | same, with `refrigerant_index` resolving hot/cold |
| `td_pinch_func` | `0 = td_pinch - min(T_hot_sections - T_cold_sections)` |

**Cecchinato factor**
```
f_UA = (1 + α_cold/α_hot · A_cold/A_hot) /
       ( (m_cold/m_cold,ref)^(-Re_cold) +
         α_cold/α_hot · A_cold/A_hot · (m_hot/m_hot,ref)^(-Re_hot) )
```

**`_calc_area_hot`** — Bell (2015) area residual, linear in `A_h`:
```
A_h = [ Σ (Q_j/lmtd_j)·(1/α_h,j + 1/(α_c,j·f_A)) ] /
      [ 1 - R_k·Σ (Q_j/lmtd_j) ]
```
`nan` if a prerequisite parameter is unset or the denominator `≤ 0`.

**Sectioning** — `_calc_sections_SI` computes per-section enthalpy/temperature
steps from `_get_steps(num_steps)` and the fluid property ranges.

### 5.8 `MovingBoundaryHeatExchanger`

Heat exchanger with a moving phase boundary. Parameters: `refrigerant_index`,
`re_exp_*`, `alpha*` (heat-transfer coefficients per phase), `area_hot`,
`area_zones`. Equations: `UA_func`, `UA_char_func`, `UA_cecchinato_func` and
the zone/area equations. The moving boundary determines the section split
from the refrigerant side.

### 5.9 `ParallelFlowHeatExchanger`

A `HeatExchanger` with parallel flow arrangement; the LMTD uses
`smoothed_lmtd` with the parallel-flow temperature differences. Base
equations otherwise.

### 5.10 `ParabolicTrough` / `SolarCollector`

Ports: `in1`, `out1` (plus heat/power connectors for `SolarCollector`).

**Parameters**: `Q`, `pr`, `dp`, `zeta_d4`, `D`, `L`, `ks`, `Tamb`, `E`
(irradiance), `A` (aperture area), `eta_opt` (optical efficiency), `Q_loss`.

**Equations**

| Key | Residual |
|---|---|
| `energy_balance_func` | `0 = m_in·(h_out - h_in) - Q` |
| `Q_func` (collector) | `0 = Q - (E·A·η_opt - Q_loss)` (simplified) |
| `Q_loss_func` | heat-loss equation from ambient, wind, etc. |
| `darcy_func` / `hazen_williams_func` | as `Pipe` (pressure drop) |

### 5.11 `HeatExchanger` subclass inventory (all)

`HeatExchanger`, `Condenser`, `Desuperheater`, `SimpleHeatExchanger`,
`NTUHeatExchanger`, `SectionedHeatExchanger`, `MovingBoundaryHeatExchanger`,
`ParallelFlowHeatExchanger`, `ParabolicTrough`, `SolarCollector`.

---

## 6. Nodes (`components/nodes/`)

All node-like components have **dynamic port counts** (`num_in`/`num_out`) and
override `inlets()`/`outlets()` (and `port_schema()`).

### 6.1 `Merge`

Ports: `in{1..num_in}`, `out1`.

**Mandatory constraints**

| Key | Residual |
|---|---|
| `mass_flow_constraints` | `0 = Σ_i m_in,i - Σ_j m_out,j` |
| `fluid_constraints` | `0 = Σ_i m_in,i·x_fl,in,i - m_out·x_fl,out` per balanced fluid |
| `energy_balance_constraints` | `0 = Σ_i m_in,i·h_in,i - m_out·h_out` |
| `pressure_constraints` | structure matrix: `p_in,i = p_out` for all but one pair (`num_i + num_o - 1` rows) |

`_balance_fluids` = sorted `variable_fluids` (fluids that are variables on the
inlets). `fluid_constraints.num_eq` is set in `_preprocess`.

**`fluid_dependents`** returns `{"scalars": [[m...] per fluid], "vectors":
[{fluid: is_var} per fluid]}` — a vector equation.

### 6.2 `Node`

Like `Merge` but with pressure equality across all inlets and outlets; used as
a generic junction. Same constraints as `Merge`.

### 6.3 `Splitter`

Ports: `in1`, `out{1..num_out}`. Mass and fluid balances, pressure equality
across outlets, energy balance. Constraints mirror `Merge` with the inlet/
outlet roles swapped.

### 6.4 `Separator`

Ports: `in1`, `out1`, `out2` (vapour/liquid). Mass, fluid, energy balances
and pressure equality. Same constraint set as `Merge` adapted for two outlets.

### 6.5 `DropletSeparator`

Ports: `in1`, `out1` (vapour), `out2` (liquid). Extends `Separator` with

| Key | Residual |
|---|---|
| `saturated_outlet_func(outconn, quality)` | `0 = h_mix_pQ(p_out, quality) - h_out` (quality 0 for liquid, 1 for vapour) |

`saturated_outlet_deriv` provides analytic derivatives.

### 6.6 `Drum`

A separator with a liquid hold-up; ports `in1` (feed), `out1` (vapour),
`out2` (liquid). Uses the `Separator` base plus drum-specific mass/energy
balances. The drum is a standard steam-cycle component.

### 6.7 `EquilibriumSeparator`

Ports: `in1`, `out1`, `out2`. Separates a two-phase inlet into saturated
vapour and liquid.

**`energy_balance_func`** — phase-dependent:
```
0 = m_in·h_in - m_out1·h_out1 - m_out2·h_out2   (two-phase inlet)
0 = m_out2                                   (liquid inlet)
0 = m_out1                                   (gas inlet)
```

**`outlet_state_func(outconn, phase)`** — `0 = h_in - h_out` if the inlet phase
matches the outlet phase, else `0 = h_mix_pQ(p_out, quality) - h_out` (quality
0 for liquid, 1 for gas).

---

## 7. Combustion (`components/combustion/`)

### 7.1 `CombustionChamber`

Ports: `in1` (air/oxidiser), `in2` (fuel), `out1` (flue gas).

**Parameters**

| Parameter | Container | Bounds | Equation / note |
|---|---|---|---|
| `lamb` | `dc_cp` | `min=1` | `lambda_func`: air/fuel ratio (`calc=_calc_lambda`) |
| `ti` | `dc_cp` | `min=0` | `ti_func`: thermal input (LHV × fuel mass flow), `calc=_calc_ti` |
| `f_nox` | `dc_cp` | `[0, 1]` | NOx generation rate (mass NO per mass fuel+air); only active if set |

**Equations**

| Key | Residual |
|---|---|
| `stoichiometry_func` | per-fluid: `0 = Σ_i x_fluid,i·m_i - Σ_j x_fluid,j·m_j + dm`, `dm` from the fuel stoichiometry (C, H, O → CO2, H2O, O2, fuel, N2, NO) |
| `energy_balance_func` | `0 = Σ_i m_i·h_i - m_out·h_out` (adiabatic) |
| `lambda_func` | `0 = lamb - (n_oxygen / n_oxygen_stoich)` |
| `ti_func` | `0 = ti - (LHV · m_fuel)` |

`_update_num_eq` sets `stoichiometry_constraints.num_eq = len(fluid_eqs_list)`
where `fluid_eqs_list` is the set of all fluids present on the combustion
connections. `get_mandatory_constraints` returns `stoichiometry_constraints`
(vector, one equation per fluid) and `energy_balance_constraints`.

**Stoichiometry details** — computes molar flows of fuel atoms (H, C, O),
stoichiometric oxygen, actual oxygen, lambda. For `lamb < 1` (fuel-rich) the
excess fuel/oxygen terms apply; for `lamb ≥ 1` the fuel is fully consumed.
`f_nox` produces a NOx term (`M_no = M_N2 + M_O2`, `n_nox = (m_air +
m_fuel)·f_nox / M_no`). The nitrogen/NO balance depends on the NOx factor.

**`lamb`** is computed (not specified) when not set: `lamb = n_oxygen /
n_oxygen_stoich`. The residual is a vector over `fluid_eqs_list`.

**`stoichiometry_dependents`** returns `{"scalars": [[m...] per fluid],
"vectors": [{fluid: is_var} per fluid]}`.

### 7.2 `DiabaticCombustionChamber`

Extends `CombustionChamber` with pressure and heat-loss terms.

**Parameters** (added)

| Parameter | Container | Bounds | Equation / note |
|---|---|---|---|
| `pr` | `dc_cp` | `min=0` | structure matrix `pr_structure_matrix` (outlet 0/inlet 0) |
| `dp` | `dc_cp` | `min=0` | structure matrix `dp_structure_matrix` |
| `eta` | `dc_cp` | `[0, 1]` | `energy_balance_func` (overridden): heat dissipation ratio relative to `ti`, `calc=_calc_eta`, `calc_deps=['ti']` |
| `Qloss` | `dc_cp` | `max=0`, `is_result` | heat dissipation, `calc=_calc_Qloss`, `calc_deps=['ti','eta']`, `limit_scale='ti'` |

The overridden `energy_balance_func` includes the `eta`·`ti` heat-loss term:
`0 = Σ_i m_i·h_i - m_out·h_out + eta·ti` (sign per TESPy's convention).

### 7.3 `CombustionEngine`

Ports: 4 fluid inlets (`in1` air, `in2` fuel, plus exhaust-related), 3 fluid
outlets, plus `power` (out) and `heat` connectors.

**Parameters**

| Parameter | Container | Equation / note |
|---|---|---|
| `P` | `dc_cp` | mechanical/electrical power output |
| `Q1` | `dc_cp` | heat to the working fluid |
| `Q2` | `dc_cp` | heat to the cooling water |
| `Qloss` | `dc_cp` | heat loss |
| `pr1`, `pr2` | `dc_cp` | pressure ratios (structure matrices, inlet/outlet 0 and 1) |
| `dp1`, `dp2` | `dc_cp` | pressure drops (structure matrices) |
| `zeta1_d4`, `zeta2_d4` | `dc_cp` | `zeta_d4_func` (both sides) |
| `zeta1`, `zeta2` | `dc_cp` | deprecated aliases |
| `tiP_char` | `dc_cc` | characteristic: thermal input vs. power |
| `Q1_char`, `Q2_char`, `Qloss_char` | `dc_cc` | offdesign heat characteristics |
| `eta_mech` | `dc_simple` | mechanical efficiency, default `0.85` |
| `T_v_inner` | `dc_simple` | inner temperature (volume-related) |

**Equations** — the energy balance is split into `Q1`/`Q2` (heat to the working
fluid and to the cooling water) and the mechanical power `P` via
`eta_mech`; pressure ratios/drops on both sides via structure matrices;
`zeta_d4` pressure loss on both sides; and the `tiP_char`/`Q*_char`
characteristic equations for offdesign. The `energy_connector_balance`
equations tie the power/heat connectors to `P`/`Q1`/`Q2`.

---

## 8. Reactors (`components/reactors/`)

Both reactors share a structure: a fuel/oxidiser side, a cooling side, and a
power connector.

### 8.1 `FuelCell`

Ports: `in1` (fuel), `in2` (oxidiser), `out1`, `out2` (flue/cooling), `power`
(out).

**Parameters**

| Parameter | Container | Bounds | Equation / note |
|---|---|---|---|
| `P` | `dc_cp` | `max=0` | power output, `_allows_var` |
| `Q` | `dc_cp` | `max=0` | `heat_func`: heat output of the cooling port |
| `pr` | `dc_cp` | `max=1` | structure matrix (cooling port) |
| `dp` | `dc_cp` | `min=0` | structure matrix (cooling port) |
| `zeta_d4` | `dc_cp` | `min=0` | `zeta_d4_func` (cooling port) |
| `zeta` | `dc_cp` | `[0, 1e15]` | deprecated alias, `is_result` |
| `e` | `dc_cp` | `max=0` | `specific_energy_func`: specific energy |
| `eta` | `dc_cp` | — | `eta_func`: efficiency |
| `eta_char` | `dc_cc` | — | `eta_char_func` (offdesign) |

**Equations**

| Key | Residual |
|---|---|
| `energy_connector_balance_func` | `0 = Ẽ_power + m_fuel·h_fuel + m_ox·h_ox - m_out1·h_out1 - m_out2·h_out2` |
| `energy_balance_func` | full energy balance including `P` and `Q` |
| `heat_func` | `0 = Q - (m_out,cool·(h_out,cool - h_in,cool))` |
| `specific_energy_func` | `0 = e - (P / m_fuel)` (or the equivalent) |
| `eta_func` | `0 = eta - (P / (m_fuel·Δh_reaction))` (or the equivalent) |
| `eta_char_func` | offdesign efficiency from a characteristic |
| `reactor_mass_flow_func` | mass-flow balance on the reactor side |

### 8.2 `WaterElectrolyzer`

Ports: `in1` (water), `out1` (hydrogen), `out2` (oxygen), `power` (in).

**Parameters**

| Parameter | Container | Bounds | Equation / note |
|---|---|---|---|
| `P` | `dc_cp` | `min=0` | power consumption, `_allows_var` |
| `Q` | `dc_cp` | `max=0` | `heat_func`: heat output of the cooling port |
| `pr` | `dc_cp` | `max=1` | structure matrix (cooling port) |
| `dp` | `dc_cp` | `min=0` | structure matrix (cooling port) |
| `zeta_d4` | `dc_cp` | `min=0` | `zeta_d4_func` (cooling port) |
| `zeta` | `dc_cp` | `[0, 1e15]` | deprecated alias, `is_result` |
| `e` | `dc_cp` | `min=0` | `specific_energy_func`, `_allows_var` |
| `eta` | `dc_cp` | — | `eta_func` |
| `eta_char` | `dc_cc` | — | `eta_char_func` |
| `gas_temperature` | `dc_cp` | — | `gas_temperature_func` |

**Equations**

| Key | Residual |
|---|---|
| `energy_connector_balance_func` | `0 = Ẽ_power - (m_H2·h_H2 + m_O2·h_O2 - m_H2O·h_H2O)` |
| `energy_balance_func` | full energy balance including `P` and `Q` |
| `heat_func` | `0 = Q - (m_out,cool·(h_out,cool - h_in,cool))` |
| `specific_energy_func` | `0 = e - (P / m_H2O)` (specific energy consumption) |
| `eta_func` | `0 = eta - (theoretical energy / actual energy)` |
| `eta_char_func` | offdesign efficiency from a characteristic |
| `gas_temperature_func` | outlet gas temperature equation |
| `reactor_mass_flow_func` | mass-flow balance on the reactor side |

---

## 9. Energy converters (`components/power/`, base `components/energy/_converter.py`)

`Generator` and `Motor` both inherit from `_EnergyConverter`, which is a
**power-port** component (no fluid ports).

### 9.1 `Generator` / `Motor`

Ports: `power_in`, `power_out`.

**Parameters** (identical for both)

| Parameter | Container | Bounds | Equation / note |
|---|---|---|---|
| `eta` | `dc_cp` | `[0, 1]` | `eta_func` + `eta_structure_matrix`, `calc=_calc_eta` |
| `delta_power` | `dc_cp` | `min=0` | `delta_power_func` + `delta_power_structure_matrix`, `calc=_calc_delta_power` |
| `eta_char` | `dc_cc` | — | `eta_char_func` (offdesign) |

**Equations**

| Key | Residual |
|---|---|
| `eta_func` | `0 = Ẽ_in·η - Ẽ_out` |
| `eta_structure_matrix(k)` | row `η` on `Ẽ_in`, `-1` on `Ẽ_out` |
| `delta_power_func` | `0 = Ẽ_in - Ẽ_out - ΔẼ` |
| `delta_power_structure_matrix(k)` | row `1` on `Ẽ_in`, `-1` on `Ẽ_out`, RHS `ΔẼ` |
| `eta_char_func` | `0 = Ẽ_in·η_design·f(expr) - Ẽ_out` |

`eta_dependents` = `[Ẽ_in, Ẽ_out]`. No mandatory constraints (no fluid
balance). The port schema is `{"powerinlets": ["power_in"], "poweroutlets":
["power_out"], "inlets": [], "outlets": []}`.

**Direction**: `Generator` converts mechanical → electrical; `Motor` converts
electrical → mechanical. The equations are identical; only the physical
direction differs (and the sign convention of the power flows).

---

## 10. Energy buses (`components/power/bus.py`, `components/heat/bus.py`; base `components/energy/_bus.py`)

`_EnergyBus` is the shared base. It sets `_energy_port` to `"power"` or
`"heat"` and generates ports `power_in{n}`/`power_out{n}` or
`heat_in{n}`/`heat_out{n}` from `num_in`/`num_out`.

### 10.1 `PowerBus` / `PowerSink` / `PowerSource`

`PowerBus` has `num_in`/`num_out` power ports. `PowerSink` has one inlet,
`PowerSource` one outlet.

**Mandatory constraint**

| Key | Residual |
|---|---|
| `energy_balance_constraints` | `0 = Σ_i Ẽ_in,i - Σ_j Ẽ_out,j` |

`energy_balance_dependents` = all `E` of the in/out connections.

### 10.2 `HeatBus` / `HeatSink` / `HeatSource`

Same structure over `HeatConnection`s. `_energy_port = "heat"`, ports
`heat_in{n}`/`heat_out{n}`. Same energy-balance equation over the `E` values.

---

## 11. Displacement machinery (`components/displacementmachinery/`)

### 11.1 `DisplacementMachine` (base)

Ports: `in1`, `out1`, `power` (in). Base for the polynomial compressors.

**Parameters** (base)

| Parameter | Container | Equation / note |
|---|---|---|
| `P` | `dc_cp` | `energy_balance_func`: `0 = P - m_in·(h_out - h_in)`, `calc=_calc_P` |
| `pr` | `dc_cp` | structure matrix `pr_structure_matrix`, `calc=_calc_pr` |
| `dp` | `dc_cp` | structure matrix `dp_structure_matrix`, `calc=_calc_dp` |

**`energy_balance_func`**: `0 = m_in·(h_out - h_in) - P` (same form as the
turbomachinery base). `_initial_dh_guess` uses the isentropic enthalpy
difference scaled by `_initial_eta_guess`.

### 11.2 `PolynomialCompressor`

Ports: `in1`, `out1`, `power` (in).

**Parameters**

| Parameter | Container | Bounds | Equation / note |
|---|---|---|---|
| `Q_diss` | `dc_cp` | `max=0`, `val=0`, `is_result` | heat dissipation, `calc=_calc_Q_diss` |
| `P` | `dc_cp` | `min=0`, `is_result` | power consumption, `calc=_calc_P` |
| `eta_vol` | `dc_cp` | `[0,1]`, `is_result` | volumetric efficiency, `calc=_calc_eta_vol` |
| `eta_s` | `dc_cp` | `[0,1]`, `is_result` | isentropic efficiency, `calc=_calc_eta_s` |
| `dissipation_ratio` | `dc_cp` | `[0,1]`, `val=0` | heat dissipation ratio relative to `P` |
| `frequency` | `dc_cp` | `[0,10000]`, `is_result`, `_allows_var` | compressor frequency |
| `rpm` | `dc_cp` | `min=0`, `is_result`, `_allows_var` | compressor speed |
| `reference_state` | `dc_simple` (dict) | — | reference state for displacement scaling |
| `eta_s_poly` | `dc_simple` (list) | — | polynomial coefficients for `eta_s` |
| `eta_vol_poly` | `dc_simple` (list) | — | polynomial coefficients for `eta_vol` |
| `eta_vol_poly_group_rpm` | `dc_gcp` | — | `eta_vol_poly_group_func`, elements `[reference_state, eta_vol_poly, rpm]` |
| `eta_vol_poly_group` | `dc_gcp` | — | `eta_vol_poly_frequency_group_func`, elements `[reference_state, eta_vol_poly, frequency]` |
| `eta_vol_group_rpm` | `dc_gcp` | — | deprecated, `eta_vol_group_func`, elements `[reference_state, eta_vol, rpm]` |
| `eta_vol_group` | `dc_gcp` | — | `eta_vol_frequency_group_func`, elements `[reference_state, eta_vol, frequency]` |
| `eta_s_poly_group` | `dc_gcp` | — | `eta_s_poly_group_func`, elements `[eta_s_poly, dissipation_ratio]` |
| `eta_s_group` | `dc_gcp` | — | `eta_s_group_func`, elements `[eta_s, dissipation_ratio]` |
| `energy_balance_group` | `dc_gcp` | — | `energy_balance_group_func`, elements `[P, dissipation_ratio]` |

**Equations**

| Key | Residual |
|---|---|
| `energy_connector_balance_func` | `0 = Ẽ_power - P` (power connector balance) |
| `energy_balance_group_func` | `0 = P - m_in·(h_out - h_in) - Q_diss` (with dissipation ratio) |
| `eta_s_group_func` | `0 = eta_s - f(dissipation_ratio, …)` (isentropic efficiency) |
| `eta_s_poly_group_func` | `0 = eta_s - poly(dissipation_ratio, coefficients)` |
| `eta_vol_group_func` / `eta_vol_frequency_group_func` | volumetric efficiency / displacement vs. rpm or frequency |
| `eta_vol_poly_group_func` / `eta_vol_poly_frequency_group_func` | polynomial volumetric efficiency |

The polynomial groups evaluate a polynomial in the scaled displacement
(from `reference_state` + `rpm`/`frequency`) using the coefficient lists.
`_adjust_to_property_limits` clamps the inlet/outlet state when the isentropic
equation is set and the isentropic outlet is out of bounds.

### 11.3 `PolynomialCompressorWithCooling`

Extends `PolynomialCompressor`.

**Ports**: `in1`, `in2` (cooling inlet), `out1`, `out2` (cooling outlet),
`power` (in).

Adds a cooling port with heat exchange. Additional parameter: `Q_diss` share
usable in the cooling port (`dc_cp`, the "share of dissipated heat usable in
cooling port"). The energy balance now accounts for the heat recovered into
the cooling side; the cooling mass flow is a result of the dissipated heat.
The base polynomial/efficiency groups are inherited.

---

## 12. Sources, sinks, subsystems

### 12.1 `Source` / `Sink`

- `Source`: one outlet (`out1`). No equations (the mass flow is determined by
  the network).
- `Sink`: one inlet (`in1`). No equations.

### 12.2 `CycleCloser`

Ports: `in1`, `out1`. Closes a cycle by forcing the outlet state to equal the
inlet state.

**Mandatory constraints** (both structure matrices)

| Key | Structure matrix | func_params |
|---|---|---|
| `pressure_equality_constraint` | `variable_equality_structure_matrix` | `{variable: "p"}` |
| `enthalpy_equality_constraint` | `variable_equality_structure_matrix` | `{variable: "h"}` |

**Parameters** (both `is_result`, for convergence diagnostics)

| Parameter | Container | Bounds | Note |
|---|---|---|---|
| `mass_deviation` | `dc_cp` | `[-, 1e-3]`, `val=0` | absolute mass-flow deviation inlet vs. outlet, `calc=_calc_mass_deviation` |
| `fluid_deviation` | `dc_cp` | `[-, 1e-5]`, `val=0` | norm of the fluid-composition deviation, `calc=_calc_fluid_deviation` |

`start_fluid_wrapper_branch` propagates the fluid wrapper from the outlet
through the branch.

### 12.3 `Subsystem` / `SubsystemInterface`

A `Subsystem` wraps a set of components as a single unit with a well-defined
interface; `SubsystemInterface` is the connection point. Used for model reuse
and for the `ModelTemplate` optimisation wrapper.

**`Subsystem` API**: `add_conns`, `_add_comps`, `get_conn`, `get_comp`,
`create_network`, `from_dict`, `from_network` (with `interface_exceptions` and
a `keep="specifications"` option). The interface propagates fluid wrappers to
the target (`propagate_wrapper_to_target`).

---

## 13. User-defined equations and variables (`tools/helpers.py`)

### 13.1 `UserDefinedEquation`

```python
UserDefinedEquation(label, func, dependents, deriv=None, conns=None,
                    comps=None, params=None)
```

- `func(ude)` → residual (scalar or vector).
- `dependents(ude)` → list of dependent variables, or
  `{"scalars": [...], "vectors": [{...}]}` for vector equations.
- `deriv(increment_filter, k, dependents=None, ude=None)` → analytic
  derivatives (optional; numeric fallback otherwise).
- `conns`/`comps` — the connections/components the equation references
  (used for the structure graph and presolve).
- `params` — arbitrary parameters passed through to `func`/`dependents`/`deriv`.

Registered via `Network.add_ud_eq(ude)` (or the component/connection
equivalent). Behaves exactly like a component equation: it gets a structure
matrix slot if `get_structure_matrix()` is defined, otherwise a residual
equation.

### 13.2 `UserDefinedVariable`

```python
UserDefinedVariable(label, val0, min_val=None, max_val=None, d=1e-4)
```

A scalar variable that is not a connection or component parameter. Has
`val_SI`, `is_var`, `get_attr`/`set_attr`, and a `_reference_container()` for
structure-matrix purposes. Registered via `Network.add_ud_var(var)`.

### 13.3 Derivative helpers

| Function | Purpose |
|---|---|
| `_partial_derivative(var, value, increment_filter)` | numeric derivative of a scalar residual w.r.t. a scalar variable |
| `_partial_derivative_vecvar(var, value, dx, increment_filter)` | numeric derivative w.r.t. one fluid component |
| `_numeric_deriv(variable, func)` | central/forward difference with the property-specific step |
| `_is_variable(var, increment_filter)` | whether a variable is active in this step |
| `_is_variable_vecvar(var, dx, increment_filter)` | same for fluid components |

Step sizes: `0.1`, `0.01`, `1e-5` depending on the property (see
`ARCHITECTURE.md` §7.4).

---

## 14. Global constants (`tools/global_vars.py`)

| Constant | Value | Use |
|---|---|---|
| `ERR` | `1e-6` | base residual error |
| `RESIDUAL_TOLERANCE` | `ERR**0.5` (`1e-3`) | raw residual acceptance |
| `SCALED_RESIDUAL_TOLERANCE` | `1e-7` | scaled residual acceptance (primary) |
| `SCALED_INCREMENT_TOLERANCE` | `1e-7` | scaled increment acceptance |
| `LIMIT_RTOL` | `1e-6` | parameter-bound tolerance |
| `FLAT_ENTHALPY_DIFFERENCE` | `5e3` | minimum enthalpy difference for starting values |
| `LINE_SEARCH_STEPS` | `5` | Armijo halvings |
| `PRIOR_WEIGHT` | `0.1` (in `problem.py`) | starting-value prior weight |
| `SINGULAR_RESCUE_*` | (in `problem.py`) | Levenberg–Marquardt rescue |
| `FLUID_ALIASES` | — | fluid name aliases |
| `COMBUSTION_FLUIDS` | — | fuel/oxidiser fluid names |
| `GAS_CONSTANT_UNI` | — | universal gas constant in TESPy units |
| `_LMTD_SMOOTHING_EPS` / `_LMTD_SMOOTHING_XI` | (in `heat_exchangers/base.py`) | smoothed-LMTD constants |

---

## 15. Network API and IO (`networks/network.py`)

### 15.1 Construction and solving

| Method | Purpose |
|---|---|
| `Network(...)` | constructor; `iterinfo`, `mode`, `units`, `design_path`, etc. |
| `add_conns(*conns)`, `add_comps(*comps)` | add connections/components |
| `remove_conns`, `remove_comps` | remove |
| `solve(mode, init_path=None, design_path=None)` | solve; `mode` = `'design'`/`'offdesign'` |
| `solve_continue()` | continue a paused solve (status 20) |
| `save(path, as_dict=False)`, `save_csv(...)` | save state / results |
| `export(...)`, `from_dict`, `from_json` | structure IO |
| `save_specifications`, `clear_specifications`, `restore_specifications` | spec persistence |
| `set_attr`, `get_attr` | generic attribute access |

### 15.2 Status codes

See `ARCHITECTURE.md` §6.6. `nw.status` after `solve()`.

### 15.3 `_prepare_design` / `_prepare_offdesign`

Switches connections and components between design and offdesign mode by
setting/unsetting the `design`/`offdesign` attribute lists. `local_offdesign`
loads individual design states from per-component/connection `design_path`
files. `_load_offdesign_state` reads the global `design_path` and individual
paths. The `_write_design_state_to_connection`/`_write_design_state_to_component`
helpers resolve labels (which may differ in isolated design files).

### 15.4 Serialization

- `export` → structure JSON: `{meta, Network, Connection, Component}`.
- `save(as_dict=True)` → state dict: results + design state, keyed by class
  name (`Connection`, component class names).
- Components/connections serialize via `_serialize()`; registries keyed by
  class name.
- `save_csv` → tabular results (connections and components).

### 15.5 `port_schema()` and `tools/schema.py`

`generate_component_schema()` / `generate_connection_schema()` produce JSON
schemas describing ports and parameters. This is the `tespy-io` contract; the
Rust port must reproduce it for round-trip compatibility.

---

## 16. Optimization (`tools/optimization.py`) — Phase 3

`OptimizationProblem` wraps a `ModelTemplate` for `pymoo`
(`ElementwiseProblem`). Flat variables/constraints/objectives, optional
`penalize`. The Rust port (Phase 3) provides an equivalent
`OptimizationProblem` over the Rust `ModelTemplate`-equivalent, with the same
variable/constraint/objective semantics. `ModelTemplate` itself
(`models/template.py`) provides `_parameter_lookup`, `solve_model_design/
offdesign`, `get_results`, `sensitivity_analysis`, and the diagram methods
(`plot_Ts_diagram_matplotlib`, `plot_logph_diagram_matplotlib`,
`plot_QT_diagram_matplotlib`) — the diagram methods are out of scope for the
core port.

---

## 17. Phase acceptance criteria

### Phase 1 — core

**Components (all equations and parameters):** `Source`, `Sink`, `CycleCloser`,
`Connection`, `Pump`, `Compressor`, `Turbine`, `Valve`, `Pipe`,
`SimpleHeatExchanger`.

**Infrastructure:** `Units` + `SI_UNITS`, `FluidBackend` (CoolProp) + mixing
rules (`ideal`, `ideal-cond`, `incompressible`, `forced-gas`), `CharLine`/
`CharMap` + default data, `Connection` (`_presolve` rules, `Ref`, derived
properties), `Component` base (`_preprocess`, `_prepare_for_solver`, structure
matrices, `zeta_d4`, `calc_results`), `Problem` (build, presolve, starting
values, solve loop, decomposition, BlockDriver, line search, singular rescue,
status codes), `UserDefinedEquation`/`UserDefinedVariable`, `Network`
(construction, solve, status, basic IO).

**Reference case:** a vapour-compression refrigeration cycle
(compressor → condenser → valve → evaporator → compressor) with a design and
an offdesign solve, producing the same connection and component results as
TESPy within 1e-6 relative tolerance.

**Definition of done:** the Phase-1 fixtures (generated by
`tools/gen_reference.py`) pass; `cargo fmt --check`, `cargo clippy -D
warnings`, `cargo test` clean (toolchain required — see `ARCHITECTURE.md` §12).

### Phase 2 — heat exchangers, nodes, buses

**Components:** all of `components/heat_exchangers/` (§5), all of
`components/nodes/` (§6), `PowerBus`/`PowerSink`/`PowerSource`,
`HeatBus`/`HeatSink`/`HeatSource`, `Generator`, `Motor`.

**Infrastructure:** two-sided heat-exchanger equations (`UA_func`, `UA_char_func`,
`ttd_*`, `eff_*`, `smoothed_lmtd`), NTU/effectiveness, sectioned/moving-boundary
sectioning, node fluid-balance vector equations, energy-bus balances.

**Definition of done:** Phase-2 fixtures pass; all Phase-1 fixtures still pass.

### Phase 3 — combustion, reactors, displacement, humid air, optimization, full IO

**Components:** `CombustionChamber`, `DiabaticCombustionChamber`,
`CombustionEngine`, `FuelCell`, `WaterElectrolyzer`,
`PolynomialCompressor(-WithCooling)`, `DisplacementMachine`,
`Subsystem`/`SubsystemInterface`, `SteamTurbine`, `TurboCompressor`.

**Infrastructure:** combustion stoichiometry, humid-air connections
(`HAConnection` + `humidair` mixing rule), optimization
(`OptimizationProblem`), full `Network` IO/schema (`export`, `save`, `from_dict`,
`schema.py`), `ModelTemplate` equivalent (solve + sensitivity, diagrams out of
scope).

**Definition of done:** Phase-3 fixtures pass; the full TESPy 0.11.4 component
and connection inventory is reproduced; round-trip IO tests pass.

---

## 18. Component class inventory (reference)

All 47 component classes, grouped. Every class must eventually be ported; the
phase column indicates the target phase.

| Class | Ports | Phase |
|---|---|---|
| `Source` | out1 | 1 |
| `Sink` | in1 | 1 |
| `CycleCloser` | in1, out1 | 1 |
| `Connection` | (see §1.1) | 1 |
| `PowerConnection` | E | 1 |
| `HeatConnection` | E | 1 |
| `Pump` | in1, out1, power-in | 1 |
| `Compressor` | in1, out1, power-in | 1 |
| `Turbine` | in1, out1, power-out | 1 |
| `Valve` | in1, out1 | 1 |
| `Pipe` | in1, out1 | 1 |
| `SimpleHeatExchanger` | in1, out1, (power/heat) | 1 |
| `HeatExchanger` | in1, in2, out1, out2 | 2 |
| `Condenser` | in1, in2, out1, out2 | 2 |
| `Desuperheater` | in1, in2, out1, out2 | 2 |
| `NTUHeatExchanger` | in1, in2, out1, out2 | 2 |
| `SectionedHeatExchanger` | in1, in2, out1, out2 | 2 |
| `MovingBoundaryHeatExchanger` | in1, in2, out1, out2 | 2 |
| `ParallelFlowHeatExchanger` | in1, in2, out1, out2 | 2 |
| `ParabolicTrough` | in1, out1 | 2 |
| `SolarCollector` | in1, out1, (heat) | 2 |
| `Merge` | in{1..n}, out1 | 2 |
| `Node` | in{1..n}, out{1..m} | 2 |
| `Splitter` | in1, out{1..n} | 2 |
| `Separator` | in1, out1, out2 | 2 |
| `DropletSeparator` | in1, out1, out2 | 2 |
| `Drum` | in1, out1, out2 | 2 |
| `EquilibriumSeparator` | in1, out1, out2 | 2 |
| `PowerBus` | power-in{1..n}, power-out{1..m} | 2 |
| `PowerSink` | power-in1 | 2 |
| `PowerSource` | power-out1 | 2 |
| `HeatBus` | heat-in{1..n}, heat-out{1..m} | 2 |
| `HeatSink` | heat-in1 | 2 |
| `HeatSource` | heat-out1 | 2 |
| `Generator` | power_in, power_out | 2 |
| `Motor` | power_in, power_out | 2 |
| `CombustionChamber` | in1, in2, out1 | 3 |
| `DiabaticCombustionChamber` | in1, in2, out1 | 3 |
| `CombustionEngine` | in{1..4}, out{1..3} | 3 |
| `FuelCell` | in1, in2, out1, out2, power-out | 3 |
| `WaterElectrolyzer` | in1, out1, out2, power-in | 3 |
| `PolynomialCompressor` | in1, out1, power-in | 3 |
| `PolynomialCompressorWithCooling` | in1, out1, power-in, (cooling) | 3 |
| `DisplacementMachine` | in1, out1, power-in | 3 |
| `SteamTurbine` | in1, out1, power-out | 3 |
| `TurboCompressor` | in1, out1, power-in | 3 |
| `Subsystem` | (interface) | 3 |
| `SubsystemInterface` | (interface) | 3 |
| `HAConnection` | (see §1.4) | 3 |
