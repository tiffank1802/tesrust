# Connexions (`tesrust::connections`)

Équivalent de `tespy.connections` (`Connection`, `PowerConnection`, `HeatConnection`, `HAConnection`, `Ref`).

Les connexions représentent les **arêtes orientées** du graphe thermodynamique : elles relient un port de sortie `(CompId, "out1")` d'un composant amont à un port d'entrée `(CompId, "in1")` d'un composant aval.

---

## 1. `Connection` (flux fluide standard)

### Variables fondamentales (SI)

| Variable | Champ `ConnectionBase` | Unité SI | Setter | Rôle |
|---|---|---|---|---|
| Débit massique \\(m\\) | `m` | `kg/s` | `set_m(val)` | Inconnue ou spécification |
| Pression \\(p\\) | `p` | `Pa` | `set_p(val)` | Inconnue ou spécification |
| Enthalpie spécifique \\(h\\) | `h` | `J/kg` | `set_h(val)` | Inconnue ou spécification |
| Composition fluide | `fluid` (`FluidComposition`) | fractions massiques | `base_mut().fluid = ...` | Vecteur de fluides |

### Spécifications secondaires d'état thermodynamique

Comme dans TESPy, une seule spécification d'enthalpie (ou de propriété dérivée) peut être fixée en complément de la pression \\(p\\). Au `presolve`, `tesrust` résout automatiquement \\(h\\) via le `FluidBackend` actif :

| Spécification | Setter | Unité SI | Résolution de \\(h\\) au `presolve` |
|---|---|---|---|
| Température \\(T\\) | `set_t(T_K)` | `K` | \\(h = h_{\text{mix}}(p, T)\\) |
| Volume massique \\(v\\) | `set_v(v)` | `m³/kg` | Inversion de \\(v(p, h) = v_{\text{spec}}\\) |
| Titre vapeur \\(x\\) | `set_x(x)` | `[0, 1]` | \\(h = h(p, Q = x)\\) (zone diphasique) |
| Surchauffe \\(\Delta T_{\text{dew}}\\) | `set_td_dew(dt)` | `K` | \\(h = h(p, T_{\text{dew}}(p) + \Delta T_{\text{dew}})\\) |
| Sous-refroidissement \\(\Delta T_{\text{bubble}}\\) | `set_td_bubble(dt)` | `K` | \\(h = h(p, T_{\text{bubble}}(p) - \Delta T_{\text{bubble}})\\) |

### Exemple

```rust,noplayground
use tesrust::components::CompId;
use tesrust::connections::{ConnId, Connection, ConnectionBase};
use tesrust::data::FluidComposition;

let mut c1 = Connection::new(ConnectionBase::new(
    ConnId(0),
    "c1",
    (CompId(0), "out1".into()),
    (CompId(1), "in1".into()),
));
c1.set_m(0.5);          // 0.5 kg/s
c1.set_p(1_200_000.0);  // 12 bar
c1.set_t(313.15);       // 40 °C
c1.base_mut().fluid = FluidComposition::from_map(&[("R134a".into(), 1.0)]);
```

---

## 2. `PowerConnection` et `HeatConnection`

Équivalents des connecteurs d'énergie pure (sans fluide) introduits dans TESPy :

- **`PowerConnection`** : transporte un flux de puissance mécanique ou électrique \\(E\\) (en `W`, quantité `Quantity::Power`) entre les ports `power` des turbomachines, `Generator`, `Motor`, `PowerBus`, `PowerSource`, `PowerSink`.
- **`HeatConnection`** : transporte un flux thermique \\(E\\) (en `W`, quantité `Quantity::Heat`) entre les ports `heat` des échangeurs, collecteurs solaires, `HeatBus`, `HeatSource`, `HeatSink`.

---

## 3. `Ref` (références design / offdesign)

`Ref` relie la grandeur d'une connexion cible à celle d'une connexion de référence `obj` selon une transformation affine :

$$x_{\text{cible}} = \text{factor} \cdot x_{\text{ref}} + \text{delta}$$

```rust,noplayground
use tesrust::connections::{ConnId, Ref};

// Le débit de c2 vaut 1.2 fois celui de c1
let r = Ref::new(ConnId(0), 1.2, 0.0);
nw.add_ref(ConnId(1), r);
```

---

## 4. `HAConnection` (Air humide)

Équivalent de `tespy.connections.HAConnection`, dédié à la psychrométrie via CoolProp `HAPropsSI` (`MixingRule::HUMIDAIR`) :

| Grandeur | Champ | Description |
|---|---|---|
| \\(m\\) | `base.m` | Débit massique d'**air sec** (`kg/s`) |
| \\(w\\) | `w` | Rapport d'humidité (`kg_eau / kg_air_sec`) |
| \\(m_{\text{HA}}\\) | `m_ha` | Débit massique d'air humide : \\(m_{\text{HA}} = m (1 + w)\\) |
| \\(m_{\text{H2O}}\\) | `m_h2o` | Débit massique d'eau : \\(m_{\text{H2O}} = m \cdot w\\) |
| \\(r\\) | `r` | Humidité relative (`[0, 1]`) |

Méthode `resolve_mass_flows()` met à jour de façon cohérente \\((m, w, m_{\text{HA}}, m_{\text{H2O}})\\) dès que deux de ces grandeurs sont connues.
