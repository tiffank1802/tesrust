# Propriétés fluides & Unités (`tesrust::fluid`, `tesrust::units`)

Équivalent de `tespy.tools.fluid_properties` et `tespy.tools.units`.

---

## 1. Le trait `FluidBackend`

Toute évaluation thermodynamique dans `tesrust` passe par le trait `FluidBackend: Send + Sync`, ce qui découple totalement le solveur et les composants de la bibliothèque de fluides :

| Méthode | Signature / Sortie | Usage |
|---|---|---|
| `t_ph(fluid, p, h)` | `PropertyBundle { t, s, v, phase }` | État complet depuis \\((p, h)\\) |
| `h_pt(fluid, p, t)` | `Result<f64>` (`J/kg`) | Ancrage d'enthalpie depuis \\((p, T)\\) |
| `h_pq(fluid, p, q)` | `Result<f64>` (`J/kg`) | Saturation liquide (`q=0`) / vapeur (`q=1`) |
| `s_ph(fluid, p, h)` | `Result<f64>` (`J/(kg·K)`) | Entropie spécifique |
| `cp_pt(fluid, p, t)` | `Result<f64>` (`J/(kg·K)`) | Capacité calorifique isobare (NTU) |
| `rho_pt(fluid, p, t)` | `Result<f64>` (`kg/m³`) | Masse volumique |
| `isentropic(fluid, p_in, h_in, p_out, rule)` | `Result<f64>` (`J/kg`) | Enthalpie isentropique \\(h(p_{\text{out}}, s(p_{\text{in}}, h_{\text{in}}))\\) |
| `h_mix_pt` / `t_mix_ph` / `s_mix_ph` / `v_mix_ph` | `Result<f64>` | Propriétés de mélanges selon `MixingRule` |
| `t_dew` / `t_bubble` | `Result<f64>` (`K`) | Températures de rosée et de bulle |
| `ha_props_si(...)` | `Result<f64>` | Air humide (`HAPropsSI` de CoolProp) |
| `fluid_formula(fluid)` | `Result<String>` | Formule chimique (ex. `{C}_{1}{H}_{4}` pour la combustion) |

---

## 2. Backends disponibles

Tous les backends retournent une erreur explicite (`Err(...)`) lorsqu'un fluide non supporté est demandé.

### `IF97Backend` (`Network::if97()`, Rust pur)
Formulation industrielle officielle IAPWS-IF97 pour l'eau et la vapeur (Région 1 liquide comprimé, Région 2 vapeur surchauffée, Région 4 saturation et frontière B23). Fluides supportés : **`"water"`, `"IF97::Water"`, `"H2O"` uniquement** (insensible à la casse).

### `IncompressibleBackend` (`Network::incompressible()`, Rust pur)
Corrélations polynomiales pour liquides incompressibles : **`"water"`, `"MEG-40%"`, `"MPG-40%"`, `"TherminolVP1"`** (extensible à l'exécution via `register_fluid(...)`).

### `CoolPropBackend` (`Network::coolprop()`, `--features coolprop`)
Wrapper FFI *thread-safe* appelant l'API C officielle de CoolProp (`PropsSI`, `HAPropsSI`, `AbstractState_factory`, `AbstractState_update_and_common_out`, `get_fluid_param_string`). Supporte toute la base CoolProp (fluides purs, préfixes `INCOMP::`/`BICUBIC::`/`TTSE::`, mélanges réels et gaz parfaits, air humide).

### `MockFluidBackend` (`Network::mock()`, tests uniquement)
Modèle analytique de gaz parfait à `c_p` constant pour `"water"`, `"air"`, `"R134a"`, `"H2O"`, `"H2"`, `"O2"`, `"N2"`, `"CO2"`, `"CH4"`. Destiné **exclusivement aux tests unitaires et au prototypage solveur**, non aux calculs physiques réels.

---

## 3. Règles de mélange (`MixingRule`)

| Règle | Constante | Inversion \\(T(p, h)\\) | Usage |
|---|---|---|---|
| `ideal` | `MixingRule::IDEAL` | Oui | Mélanges de gaz parfaits |
| `ideal-cond` | `MixingRule::IDEAL_COND` | Oui | Fluides purs et mélanges condensables (défaut TESPy) |
| `incompressible` | `MixingRule::INCOMPRESSIBLE` | Oui | Liquides incompressibles |
| `forced-gas` | `MixingRule::FORCED_GAS` | Non | Gaz forcés sans inversion de phase |
| `humidair` | `MixingRule::HUMIDAIR` | n/a | Air humide via `HAPropsSI` |

---

## 4. Système d'unités (`tesrust::units`)

Toutes les équations internes sont résolues en **unités SI strictes** (`kg/s`, `Pa`, `J/kg`, `K`, `W`, `m³/kg`, `J/(kg·K)`).
La structure `Units` reproduit `tespy.tools.units.Units` avec conversions affines (`to_si`, `from_si`) gérant les décalages de zéro (`degC`, `degF`, `K`) et les préfixes courants (`bar`, `MPa`, `kJ/kg`, `kW`, `MW`, `deg`).
