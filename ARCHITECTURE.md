# tesrust — Architecture

**Status:** Phase 0 (audit) — design proposal, no code written yet.
**Reference implementation:** TESPy `v0.11.4` (`github.com/oemof/tespy`, tag `v0.11.4`, commit `75c5edf830edb1254996a2fc113a1376fe3636b3`). TESPy is MIT-licensed, © Francesco Witte. The port must preserve that licence and attribution.

This document describes the crate layout and the design of the core abstractions
needed to reproduce TESPy's behaviour in Rust. It is the companion to
`PARITY.md`, which enumerates what must be implemented for each phase.

---

## 1. Design goals

1. **Numerical parity with TESPy 0.11.4** on the same model inputs: component
   residuals, Jacobian structure, solver escalation order, status codes, and
   post-processed parameter values must agree to tight tolerances.
2. **Differentiable-by-construction**: the whole model is a sparse
   Newton system. Residuals and their partial derivatives are the product; no
   black-box autodiff is needed, but the structure must make analytic Jacobians
   easy to attach.
3. **Pluggable fluid back ends.** TESPy delegates every thermodynamic property
   call to a `FluidPropertyWrapper`. The Rust port must keep that seam so
   CoolProp (via FFI), a pure-Rust IF97 implementation, and incompressible
   tables can all be swapped without touching the model.
4. **Deterministic and testable.** The reference fixture suite
   (`tools/gen_reference.py`, see §9) is the primary acceptance test; every
   equation has a golden-value test derived from a run of the pinned TESPy.

---

## 2. Reference architecture, in one picture

```
Network ──┬── Connection (m, p, h, fluid, …)     ← unknowns + specs
          ├── Component (inlets/outlets)          ← equations (func + dependents)
          └── Solver (Problem)
                  ├─ StructureGraph   affine elimination, cycle detection
                  ├─ _presolve        fluid vectors, specs, property determination
                  ├─ starting values  seed / propagate / flow presolve
                  └─ solve_loop       decomposition → BlockDriver → Newton
```

TESPy's `Network` is a thin container; the real work is in
`solver/problem.py`. A `Network.solve()` call performs:

1. `build()` — assemble structure matrices + equations, run `StructureGraph`.
2. `_presolve()` — resolve fluid compositions, apply specifications, determine
   connection properties from given state variables.
3. `_prepare_for_solver()` — order unknowns, build incidence maps.
4. `check_determination()` — under/over-determined detection (status 11/12).
5. `_seed_starting_values()` / `propagate_starting_values()` /
   `presolve_flow_variables()` — three-tier starting-value machinery.
6. `solve_loop()` — decompose into Dulmage–Mendelsohn blocks, drive each block
   through `BlockDriver` (scalar bracketing → remainder → full Newton), with
   line search, singular rescue, and oscillation damping.

The Rust port mirrors this pipeline 1:1 at the module level.

---

## 3. Crate layout

A single crate is enough for Phases 1–3; split only if build times or the
WASM target demand it. Proposed layout:

```
tesrust/
├── Cargo.toml                     # workspace or single package
├── src/
│   ├── lib.rs                     # re-exports
│   ├── error.rs                   # TESPyNetworkError, TESPyConnectionError,
│   │                              #   TESPyComponentError, TESPyConvergenceError
│   ├── prelude.rs
│   │
│   ├── data/                      # data containers (the "dc_*" family)
│   │   ├── mod.rs
│   │   ├── property.rs            # FluidProperties (dc_prop), ComponentProperties (dc_cp)
│   │   ├── composition.rs         # FluidComposition (dc_flu)
│   │   ├── characteristic.rs      # CharLine, CharMap containers (dc_cc, dc_cm, dc_gcc, dc_gcp)
│   │   └── simple.rs              # SimpleDataContainer (dc_simple)
│   │
│   ├── units/
│   │   ├── mod.rs                 # Units, SI_UNITS, is_compatible
│   │   └── quantities.rs          # quantity enum (mass_flow, pressure, …)
│   │
│   ├── fluid/
│   │   ├── mod.rs                 # FluidBackend trait + registry
│   │   ├── backend.rs             # the trait
│   │   ├── coolprop.rs            # CoolProp FFI backend
│   │   ├── incompressible.rs      # incompressible-table backend
│   │   ├── if97.rs                # (Phase 3+) pure-Rust IF97 backend
│   │   ├── mixtures.rs            # mixing-rule registry + dispatch
│   │   └── properties.rs          # h_mix_ph, s_mix_ph, T_ph, … + numeric derivatives
│   │
│   ├── characteristics/
│   │   ├── mod.rs
│   │   ├── line.rs                # CharLine (1-D interpolation)
│   │   └── map.rs                 # CharMap (2-D interpolation)
│   │
│   ├── connections/
│   │   ├── mod.rs
│   │   ├── base.rs                # ConnectionBase, port bookkeeping
│   │   ├── connection.rs          # Connection: variables, _presolve rules,
│   │   │                          #   T/v/x/td_dew/td_bubble, fluid_balance, calc_results
│   │   ├── ref.rs                 # Ref (design-value reference)
│   │   ├── power.rs               # PowerConnection
│   │   ├── heat.rs                # HeatConnection
│   │   └── humidair.rs           # HAConnection
│   │
│   ├── components/
│   │   ├── mod.rs                 # Component trait + registry
│   │   ├── base.rs                # Component: constraints, _preprocess,
│   │   │                          #   _prepare_for_solver, structure matrices,
│   │   │                          #   zeta_d4 / pr / dp helpers, calc_results
│   │   ├── basics.rs              # Source, Sink, CycleCloser
│   │   ├── turbomachinery/       # base, compressor, pump, turbine,
│   │   │                          #   steam_turbine, turbocompressor
│   │   ├── displacementmachinery.rs # DisplacementMachine, PolynomialCompressor(-WithCooling)
│   │   ├── piping/               # Pipe, Valve
│   │   ├── heat_exchangers/      # base, simple, heat_exchanger, condenser,
│   │   │                          #   desuperheater, ntu, sectioned, movingboundary,
│   │   │                          #   parallel, parabolic_trough, solar_collector
│   │   ├── nodes/                # Merge, Node, Splitter, Separator,
│   │   │                          #   DropletSeparator, Drum, EquilibriumSeparator
│   │   ├── combustion/           # base, combustion_chamber, diabatic, engine
│   │   ├── reactors/             # fuel_cell, water_electrolyzer
│   │   ├── power/                # generator, motor, bus, sink, source
│   │   ├── heat/                 # heat bus, heat sink, heat source
│   │   ├── subsystem.rs          # Subsystem, SubsystemInterface
│   │
│   ├── solver/
│   │   ├── mod.rs
│   │   ├── problem.rs             # Problem: build / presolve / solve_loop
│   │   ├── structure.rs           # StructureGraph, affine DFS, cycle detection
│   │   ├── decomposition.rs       # Dulmage–Mendelsohn blocks
│   │   ├── strategies.rs          # NewtonStrategy, ScalarBracketingStrategy, BlockDriver
│   │   ├── line_search.rs         # Armijo backtracking
│   │   ├── singular.rs            # Levenberg–Marquardt rescue
│   │   └── diagnostics.rs         # status codes, presolve log
│   │
│   ├── helpers/
│   │   ├── mod.rs                 # UserDefinedEquation, UserDefinedVariable, solve()
│   │   ├── derivatives.rs         # _partial_derivative, _numeric_deriv
│   │   └── random.rs              # seeded_random
│   │
│   ├── network/
│   │   ├── mod.rs                 # Network: add/remove, solve, IO
│   │   ├── io.rs                  # from_dict/from_json, export, save, save_csv
│   │   └── schema.rs              # JSON schema generation (tespy-io)
│   │
│   ├── optimization/
│   │   └── mod.rs                 # OptimizationProblem (pymoo-equivalent), later
│   └──
├── tools/
│   ├── gen_reference.py           # golden-fixture generator (Python, runs TESPy)
│   └── fixtures/                  # versioned JSON golden outputs
└── tests/
    ├── fixtures/                  # same JSONs, consumed by Rust tests
    ├── component_tests.rs
    ├── solver_tests.rs
    ├── network_tests.rs
    └── …
```

**Why one crate:** the components share the data-container, fluid and solver
types heavily. A workspace with many crates would add friction to the
cross-cutting `dependents`/Jacobian plumbing without reducing coupling. The
split above is by *module*, not by crate boundary; it is still cleanly layered
so a future `tesrust-fluid` extraction is a mechanical move.

---

## 4. The core abstraction: a component is a sparse equation provider

This is the single most important design decision, because every one of the 47
TESPy component classes and all `UserDefinedEquation`s conform to it.

### 4.1 Equation description

An equation is identified by a **key** (`str`): either a mandatory-constraint
name (`"mass_flow_constraints"`, `"fluid_constraints"`, `"energy_balance_constraints"`,
`"energy_connector_balance"`, …) or a parameter name (`"P"`, `"eta_s"`,
`"UA_char"`, …). Each equation carries:

| Field | Meaning |
|---|---|
| `func()` | returns the residual value (scalar or `Vec<f64>` for vector equations) |
| `dependents()` | returns which variables the residual depends on — drives the Jacobian |
| `deriv(increment_filter, k, dependents)` | optional analytic partial derivatives written into the Jacobian row `k` |
| `num_eq` / `num_eq_sets` | how many equations this key contributes |
| `structure_matrix` | optional: writes affine rows directly into the structure matrix instead of a `func` |

In Rust this becomes a trait object or an enum:

```rust
pub enum Equation {
    // residual computed from a closure, derivatives analytic or numeric
    Func {
        func: Box<dyn Fn(&ComponentCtx) -> Result<Residual, Error>>,
        dependents: Box<dyn Fn(&ComponentCtx) -> Dependents>,
        deriv: Option<Box<dyn Fn(&mut Jacobian, &IncrementFilter, usize, &Dependents)>>,
        num_eq: usize,
    },
    // affine row: matrix * x = rhs, no residual needed
    Structure {
        matrix: Box<dyn Fn(&mut StructureMatrix, usize, &ComponentCtx)>,
        num_eq_sets: usize,
    },
}
```

### 4.2 The `Component` trait

```rust
pub trait Component {
    fn label(&self) -> &str;
    fn inlets(&self) -> Vec<&str>;          // or num_in / dynamic ports
    fn outlets(&self) -> Vec<&str>;
    fn power_inlets(&self) -> Vec<&str>;
    fn power_outlets(&self) -> Vec<&str>;
    fn heat_inlets(&self) -> Vec<&str>;
    fn heat_outlets(&self) -> Vec<&str>;

    fn get_mandatory_constraints(&self) -> Vec<EquationKey>;
    fn get_bypass_constraints(&self) -> Vec<EquationKey>;
    fn get_parameters(&self) -> Vec<Parameter>;   // the dc_* containers

    // starting-value hooks
    fn initial_state(&self, port: &str) -> Option<InitialState>;
    fn initialise_source(&self, conn: &Connection, key: &str) -> f64;
    fn initialise_target(&self, conn: &Connection, key: &str) -> f64;
    fn initial_affine_edges(&self) -> Vec<AffineEdge>;
    fn initial_temperature_edges(&self) -> Vec<TemperatureEdge>;
    fn initial_dh_guess(&self) -> f64;
    fn separate_flat_enthalpy_starts(&self, seeded: &mut [f64]) -> usize;

    // entropy / post-processing hooks
    fn entropy_balance(&self) -> f64;
    fn calc_results(&self, units: &Units) -> (bool, bool);
}
```

The **base implementation** (`components/base.rs`) supplies everything that is
generic: `_preprocess` (build the constraint/parameter equation set, set up
structure matrices and RHS), `_prepare_for_solver` (assign `dependents`, build
the equation lookup, fill the Jacobian), `_setup_user_imposed_constraints`
(parameter specs, characteristic defaults, group specs), `calc_parameters`,
`check_parameter_bounds`, `collect_results`, and the structure-matrix helpers
`pr_structure_matrix`, `dp_structure_matrix`, `variable_equality_structure_matrix`,
plus `zeta_d4_func`/`zeta_d4_dependents` and `_calc_zeta_d4`.

**Key design point — dependents, not full Jacobians.** TESPy never computes a
full Jacobian symbolically. It asks each equation for its *dependents* and then
either evaluates an analytic `deriv` or falls back to numeric differentiation
over exactly those dependents (`helpers/derivatives.rs`). This keeps the Jacobian
sparse by construction and makes the Rust port both smaller and faster than a
naive autodiff approach. The Rust `Equation` trait must expose the same
`dependents()` → `deriv()` or numeric-fallback path.

### 4.3 `_preprocess` and `_prepare_for_solver` — the two-phase build

TESPy builds equations in two passes because structure-matrix equations (affine,
no residual) and residual equations are handled differently by the solver:

- **`_preprocess(row_idx)`** runs during network assembly. It resets the
  constraint set (bypass vs. mandatory), allocates `_structure_matrix` / `_rhs`
  / `_equation_set_lookup`, writes each structure-matrix constraint's rows at
  the given row offset, then calls `_setup_user_imposed_constraints` to add
  parameter equations (also as structure rows when the parameter uses a
  structure matrix, e.g. `dp`, `pr`) and to resolve characteristic defaults and
  group-specification logic.
- **`_prepare_for_solver(system_dependencies, eq_counter)`** runs after
  presolve. It assigns `_scalar_dependents` / `_vector_dependents` /
  `_first_eq_index` per equation, builds `_equation_lookup` and the
  scalar/vector dependents lookups, and fills `self.jacobian`/`self.residual`.

The Rust `Component` must expose both hooks so `Problem` can drive them in the
same order. `system_dependencies` (equations removed by the structure
elimination) is passed in so removed equations are skipped.

### 4.4 Data containers carry the equation metadata

The `dc_*` family is not just a value holder. Each container carries the
equation's `func`, `dependents`, `deriv`, `num_eq`, bounds, `quantity`, and a
`is_set`/`is_var` flag. This is why `get_parameters()` is the single place a
component declares all of its equations. In Rust, `Parameter` is an enum:

```rust
pub enum Parameter {
    Property(ComponentProperty),     // dc_cp: value + func + bounds + calc
    Composition(ComponentCharacteristic), // dc_cc: CharLine-based
    Map(ComponentMap),               // dc_cm: CharMap-based
    Group(ComponentPropertyGroup),   // dc_gcp: multi-element group equation
    GroupChar(ComponentCharacteristicGroup), // dc_gcc
    Simple(SimpleDataContainer),     // dc_simple: flag/angle-like
}
```

`is_set`, `is_var`, `min_val`, `max_val`, `quantity`, and the `calc`
post-processing callback are part of these structs. The `calc` callbacks are
ordered topologically by `calc_deps` (`_topological_sort` in the base), which
the Rust port must reproduce for `calc_results`.

---

## 5. Connections as unknowns + property resolvers

`Connection` is the unit of unknowns. The essential variables are **`m` (mass
flow), `p` (pressure), `h` (specific enthalpy)** and the **fluid composition
vector** (`dc_flu`, one entry per network fluid). Everything else — `T`, `v`,
`x`, `td_dew`, `td_bubble`, `vol`, `s` — is derived.

### 5.1 The `_presolve` determination rules

This is the most subtle part of TESPy and the most important to port exactly.
Given the solver unknowns `(m, p, h)`, a connection determines the missing
enthalpy from whichever two of `(T, v, x, td_dew, td_bubble)` were specified:

| Specified combination | How `h` is obtained |
|---|---|
| `T` | `h_mix_pT` |
| `v` | invert `v_mix_ph` in `h` by Newton (`inverse_temperature_mixture`-style) |
| `x` | `h_mix_pQ` |
| `td_dew` | `h` at `T = T_dew(p) + td_dew` |
| `td_bubble` | `h` at `T = T_bubble(p) - td_bubble` |
| none | leave `h` as an unknown |

`T_dew`/`T_bubble` come from the fluid backend. The Rust `Connection` must
implement the same dispatch, including the special cases (e.g. `td_dew`/
`td_bubble` reduce to `T` for incompressible fluids; `x` only valid in the
two-phase region).

### 5.2 Derived properties and `calc_results`

After convergence, `Connection.calc_results()` computes `T`, `v`, `x`, `vol`,
`s`, and validates `fluid_balance`. In Rust this is a method on `Connection`
taking a `&dyn FluidBackend` and the connection's `mixing_rule`.

### 5.3 `Ref`

`Ref` is a design-value reference: `m_ref`, `p_ref`, `h_ref`, `T_ref`, `v_ref`
store the design-point value of a property and can be set in offdesign via a
factor (`ref`) or a fixed value. This is used heavily by offdesign calculations
and characteristic expressions (`get_char_expr`). The Rust port needs a
`Ref` struct with the same `factor`/`value` semantics and the same
`is_set`/`is_var` rules.

### 5.4 Other connection types

- `PowerConnection` / `HeatConnection`: single `E` (energy flow) variable, no
  fluid. `HeatConnection` is a subclass with a different default `d` (1e-4) and
  the `heat` quantity.
- `HAConnection`: humid-air connection; adds `mHA`, `mH2O`, `w` and uses the
  `humidair` mixing rule backed by CoolProp's `HAPropsSI`. This is the only
  connection type whose property functions live in the humid-air mixing rule,
  not in the standard mixtures module.

---

## 6. The solver

The solver is where parity is hardest. The Rust port must reproduce the
*order* and *numerics* of TESPy's pipeline, not just the final answer.

### 6.1 `StructureGraph` — affine elimination

Before solving, TESPy eliminates all structure-matrix (affine) equations. It
builds a graph of the unknowns, finds affine relationships
(`outlet = factor * inlet + offset`), detects cycles (which raise an error) and
solves for reference containers. `StructureGraph` exposes:

- adjacency over affine edges,
- cycle detection,
- a DFS that computes the factor/offset for each affine relation.

In Rust this is a small graph crate-level module (`solver/structure.rs`) using
an adjacency map; the DFS and cycle detection are straightforward but must match
TESPy's exact graph construction from the structure matrices.

### 6.2 Decomposition — Dulmage–Mendelsohn

`solver/decomposition.py` splits the system into strongly-connected blocks via
maximum bipartite matching (Hopcroft–Karp) over the Jacobian's non-zero
structure. Fluid fractions are kept in one block. Each block is classified as
scalar, square, under- or over-determined.

The Rust port should use a sparse linear-algebra crate with bipartite matching
(`petgraph` has matching; or implement Hopcroft–Karp directly on the sparse
pattern). The block classification and ordering must match TESPy so that the
`BlockDriver` escalation order is identical.

### 6.3 `BlockDriver` — the solve escalation

`solver/strategies.py` defines the precedence order used to solve each block:

1. **Scalar blocks** (one equation, one unknown) are solved by
   `ScalarBracketingStrategy` — a bracketing/Newton hybrid that handles the
   bounds.
2. **Remainder blocks** are solved by a simultaneous Newton step restricted to
   that block.
3. **Full simultaneous** Newton is used when escalation to the whole system is
   needed.

The Rust `BlockDriver` must implement the same escalation, the same acceptance
criterion (scaled residual < `SCALED_RESIDUAL_TOLERANCE` = 1e-7 twice, or a
deeper check; scaled increment < `SCALED_INCREMENT_TOLERANCE` = 1e-7), and the
same fallback to full simultaneous solving.

### 6.4 Newton, line search, singular rescue, damping

`solve_loop` in `problem.py` orchestrates:

- **Newton step**: `dx = -J⁻¹ · r`, computed on the sparse system.
- **Line search**: Armijo backtracking with up to `LINE_SEARCH_STEPS` (5)
  halvings on stagnation or failure.
- **Singular rescue**: Levenberg–Marquardt (damped least squares), up to
  `SINGULAR_RESCUE_MAX_ATTEMPTS` (20).
- **Oscillation damping**: when a residual row flips sign between iterations,
  the increments for those rows are halved.
- **Robust relaxation**: a final relaxation of the increment to avoid
  overshooting.

These are all in `solver/` and must be ported with the same constants
(`global_vars.py`) and the same acceptance logic.

### 6.5 Starting values

Three tiers, in order:

1. **`_seed_starting_values`** — assigns initial values from user-set
   specifications, component `initial_state` hints, and a least-squares fit of
   the temperature field.
2. **`propagate_starting_values`** — propagates known values through affine
   edges via a least-squares solve, filling in what the seed did not reach.
3. **`presolve_flow_variables`** — a bounded least-squares pass over the flow
   variables (`m`, and the `E` of power/heat connections), using the flow
   presolve equations while ignoring rows listed in
   `_flow_presolve_ignored_rows`.

Component hooks (`initial_affine_edges`, `initial_temperature_edges`,
`initial_dh_guess`, `separate_flat_enthalpy_starts`, `initialise_source/target`)
are called at the right points. `FLAT_ENTHALPY_DIFFERENCE` (5e3) is the
minimum enthalpy difference imposed to avoid singular Jacobians at the start.

### 6.6 Status codes

| Status | Meaning |
|---|---|
| 0 | converged |
| 1 | converged with warnings |
| 2 | no progress |
| 3 | singular Jacobian |
| 11 | under-determined |
| 12 | over-determined |
| 20 | paused on a block |

The Rust `Network.status` must reproduce these exactly.

---

## 7. Fluid properties — the `FluidBackend` trait

TESPy's `tools/fluid_properties/` is a clean two-layer design:

- **`wrappers/base.py`** defines the `FluidPropertyWrapper` API: `T_ph`,
  `h_pT`, `h_pQ`, `s_ph`, `viscosity_ph`, `phase_ph`, and the limit properties
  `_T_min`, `_T_max`, `_p_min`, `_p_max`, `_p_crit`, `_T_crit`, plus
  `_molar_mass`. Each backend implements this.
- **`functions.py`** is the mix-dispatch layer: `h_mix_ph`, `s_mix_ph`,
  `T_ph_mix`, `v_mix_ph`, etc. It looks up the mixing rule from
  `mixtures.py`, calls the backend's single-fluid or mixture function, and
  provides numeric derivatives (`d = 0.1 / 0.01 / 1e-5` depending on the
  property) when an analytic derivative is not supplied.

### 7.1 The Rust `FluidBackend` trait

```rust
pub trait FluidBackend: Send + Sync {
    fn name(&self) -> &str;
    fn molar_mass(&self, fluid: &str) -> f64;

    // limits
    fn t_min(&self, fluid: &str) -> f64;
    fn t_max(&self, fluid: &str) -> f64;
    fn p_min(&self, fluid: &str) -> f64;
    fn p_max(&self, fluid: &str) -> f64;
    fn p_crit(&self, fluid: &str) -> f64;
    fn t_crit(&self, fluid: &str) -> f64;

    // single-fluid properties (p, h) -> (T, s, v, phase, …)
    fn t_ph(&self, fluid: &str, p: f64, h: f64) -> Result<PropertyBundle, Error>;
    fn h_pt(&self, fluid: &str, p: f64, t: f64) -> Result<f64, Error>;
    fn h_pq(&self, fluid: &str, p: f64, q: f64) -> Result<f64, Error>;
    fn s_ph(&self, fluid: &str, p: f64, h: f64) -> Result<f64, Error>;
    fn viscosity_ph(&self, fluid: &str, p: f64, h: f64) -> Result<f64, Error>;
    fn phase_ph(&self, fluid: &str, p: f64, h: f64) -> Result<Phase, Error>;

    // saturation
    fn t_dew(&self, fluid: &str, p: f64) -> Result<f64, Error>;
    fn t_bubble(&self, fluid: &str, p: f64) -> Result<f64, Error>;

    // mixtures: take a composition vector + mixing rule
    fn h_mix_pt(&self, fluids: &[&str], x: &[f64], p: f64, t: f64, rule: MixingRule) -> Result<f64, Error>;
    fn t_mix_ph(&self, fluids: &[&str], x: &[f64], p: f64, h: f64, rule: MixingRule) -> Result<f64, Error>;
    // … s, v, viscosity, phase, T_dew/T_bubble for mixtures
}
```

`PropertyBundle` bundles `t`, `s`, `v`, `phase` so a single call fills several
derived quantities.

### 7.2 Mixing rules

`MixingRuleRegistry` is a runtime-extensible registry keyed by rule name. The
rules are:

| Rule | Behaviour | `T_ph_inversion` | `T_ps_inversion` |
|---|---|---|---|
| `ideal` | ideal mixture | yes | yes |
| `ideal-cond` | ideal, condensed phases | yes | yes |
| `incompressible` | incompressible tables | yes | yes |
| `forced-gas` | forced-gas (no T-inversion) | **no** | **no** |
| `humidair` | CoolProp `HAPropsSI` | n/a | n/a |

The `T_*_inversion` flags tell the property layer whether it is allowed to
invert a `T_ph`/`T_ps` relation (the forced-gas rule cannot, which changes the
solver's variable choice). The Rust registry must be extensible in the same way
(`MixingRuleRegistry::register(name, ..)`) and the flags must gate the same
decisions.

### 7.3 Backends

- **CoolProp (default, Phase 1–2):** via FFI to the CoolProp C library. The
  sandbox has CoolProp 8.1.0 available through Python; the Rust crate should
  bind the same C API (`CoolProp.h`). The `INCOMP` / incompressible-fluid
  support in CoolProp maps to the `incompressible` mixing rule.
- **Incompressible tables:** TESPy has a dedicated backend reading tabulated
  incompressible-fluid data. The Rust port can read the same tables.
- **IAPWS / Pyromat / Thermopack:** TESPy registers these as alternative
  wrappers; the Rust port can provide an IF97 implementation in Phase 3+ and
  treat the others as out of scope (documented).
- **Humid air:** CoolProp's `HAPropsSI` only. This is a backend-level feature,
  so the CoolProp backend must expose it.

### 7.4 Numeric derivatives

`functions.py` provides numeric derivatives with step sizes depending on the
property (`0.1`, `0.01`, `1e-5`). The Rust port must use the **same step
sizes** to reproduce TESPy's numeric-derivative values when an analytic
`deriv` is not supplied. This is a parity-sensitive detail.

### 7.5 Friction factors

`tools/fluid_properties/helpers.py` implements `darcy_friction_factor` with
Blasius, Hanakov, Prandtl–Karman and Colebrook correlations, plus
`get_mixture_temperature_range` and `inverse_temperature_mixture` (Newton,
`tol_rel = 1e-9`). These are pure functions and port directly.

---

## 8. Units

`tools/units.py`:

- `SI_UNITS`: a quantity → base-SI-unit map.
- `Units`: cached affine conversions (`value_to_SI`, `SI_to_value`), default
  units per quantity, and compatibility rules (`is_compatible`).
- Plain numbers take the network's default units; `pint` quantities pin units.

The Rust port needs a `Units` struct with the same defaults and the same
affine (multiplicative + additive offset, for non-affine quantities like
`degC`/`degF`) conversion. The angle unit is deliberately degrees. The default
ranges are `m_range_SI = [-1e12, 1e12]`, `p_range_SI = [2e2, 300e5]`,
`h_range_SI = [1e3, 7e6]`.

---

## 9. Characteristics

`tools/characteristics.py`:

- `CharLine`: 1-D piecewise-linear interpolation via `searchsorted`, with
  **clamp** or **linear extrapolation** (`extrapolate=True`).
- `CharMap`: 2-D bilinear interpolation, same extrapolation option.
- `load_default_char(component, parameter, function_name, char_type)` loads
  defaults from `src/tespy/data/char_lines.json` / `char_maps.json` (10
  components, 24 line entries; TurboCompressor has 2 map entries).
- `load_custom_char` reads from `~/.tespy/data`.

The Rust port reads the same JSON files (vendored into the crate's data
directory) and implements the same interpolation and extrapolation semantics.
The `extrapolate` flag matters for convergence: without it, derivatives go to
zero outside the map, which breaks the Newton step (see the `Pump` docstring
example).

---

## 10. IO and schema

`tools/schema.py` generates JSON schemas for components and connections
(port + parameter descriptions) — this is the `tespy-io` contract.

`Network.export` produces a structure JSON (meta / Network / Connection /
Component). `save` produces a state JSON (results + design state via `as_dict`).
`from_dict` / `from_json` rebuild a network. `save_csv` writes tabular results.

Components/connections serialize via `_serialize()`. Registries are keyed by
class name, so the Rust registry must key by `type_name()` for the same
round-trip behaviour. The Rust port should mirror `schema.py` exactly for
`tespy-io` compatibility, including the `port_schema()` method on components
(which describes fixed vs. variable port counts).

---

## 11. Verification strategy

Parity is verified by **golden fixtures**, not by re-implementing TESPy's test
suite in Rust.

1. **`tools/gen_reference.py`** (Python, runs against the pinned installed
   TESPy 0.11.4): for each reference case, builds the model, solves it, and
   dumps to a versioned JSON:
   - the model definition (components, connections, parameters, specs, units,
     fluids, mixing rules, design/offdesign attributes),
   - the solver status and diagnostics,
   - all connection results (`m`, `p`, `h`, `T`, `v`, `x`, `vol`, `s`, fluid),
   - all component parameter results (`P`, `Q`, `eta_s`, `UA`, `pr`, `dp`, …),
   - the `_presolve_log` records (`specification` / `derived` / `combination`).
2. **Rust tests** load the same JSONs and assert that the Rust solver produces
   the same results within a tight tolerance (1e-6 relative for most
   properties; tighter where TESPy's own convergence tolerances allow).
3. **Equation-level tests** for each component: construct the component,
   evaluate each `func` at a known state, and compare against the value
   computed by TESPy for the same state. This isolates equation parity from
   solver parity.

The fixture JSONs are the single source of truth for both sides, so the
Python generator and the Rust consumer must agree on the schema. Keep the
schema in `tools/fixture_schema.json` and validate both sides against it.

---

## 12. Risks and open questions

| Risk | Impact | Mitigation |
|---|---|---|
| **No Rust toolchain in the sandbox** | Cannot run `cargo fmt/clippy/test` here; per-phase DoD unverifiable in this environment. | Resolve before Phase 1: install rustup/apt toolchain if network allows, or have the user provide one. |
| **CoolProp FFI in Rust** | The CoolProp C API is C, not Rust; binding it requires an FFI layer and careful error handling. | Use a thin `extern "C"` binding; wrap in a safe Rust API. CoolProp 8.1.0 is available in the sandbox for reference. |
| **Numeric-derivative parity** | Different step sizes produce slightly different Jacobians, which can change convergence paths and final values. | Hard-code TESPy's step sizes (`0.1`, `0.01`, `1e-5`) exactly. |
| **Decomposition order parity** | A different block order can change which strategy solves a block and thus the final result on non-converged or ill-conditioned cases. | Implement the same Dulmage–Mendelsohn + block classification; test on the same fixtures. |
| **Starting-value sensitivity** | The three-tier starting-value machinery is heuristic; small differences can change convergence. | Port the hooks and the least-squares passes exactly; verify on the `test_starting_value_guesses` fixtures. |
| **Component surface is large** | 47 component classes, each with multiple parameters and equations. | Phase the rollout by component family (see `PARITY.md`); each phase adds a family plus its fixtures. |
| **Humid air and combustion** | These depend on CoolProp's `HAPropsSI` and on fuel definitions that are not pure thermodynamics. | Keep them behind the backend seam; Phase 3+; verify against TESPy fixtures with the same fuel definitions. |

---

## 13. Phase mapping (summary)

| Phase | Scope | Key modules |
|---|---|---|
| **1** | Core fluid mechanics: `Source`, `Sink`, `CycleCloser`, `Connection`, `Pump`, `Compressor`, `Turbine`, `Valve`, `Pipe`, `SimpleHeatExchanger`, solver + fluid backend + units + characteristics. Vapour-compression reference case. | `data/`, `units/`, `fluid/`, `characteristics/`, `connections/`, `components/{basics,turbomachinery,piping,heat_exchangers/simple}`, `solver/`, `helpers/`, `network/` |
| **2** | Two-sided heat exchangers (`HeatExchanger`, `Condenser`, `Desuperheater`, `NTU`, `Sectioned`, `MovingBoundary`, `ParallelFlow`), solar collectors, nodes (`Merge`, `Node`, `Splitter`, `Separator`, `DropletSeparator`, `Drum`, `EquilibriumSeparator`), power/heat buses, `Generator`/`Motor`. | `components/heat_exchangers/*`, `components/nodes/*`, `components/power/*`, `components/heat/*` |
| **3** | Combustion, reactors, displacement machinery, `Subsystem`, humid air, optimization, full IO/schema. | `components/combustion/*`, `components/reactors/*`, `components/displacementmachinery.rs`, `connections/humidair.rs`, `optimization/`, `network/schema.rs` |

The exact per-component inventory and equations are in `PARITY.md`.
