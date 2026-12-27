# Composants basiques (`basics`, `cycle_closer`)

Équivalent de `tespy.components.basics` (`Source`, `Sink`, `CycleCloser`, `SubsystemInterface`).

---

## 1. `Source` et `Sink`

Délimitent les frontières ouvertes d'un réseau thermodynamique.

| Composant | Ports | Équations | Rôle |
|---|---|---|---|
| `Source` | `out1` | Aucune | Point d'entrée de fluide dans le réseau |
| `Sink` | `in1` | Aucune | Point de sortie de fluide hors du réseau |

```rust,noplayground
use tesrust::components::{CompId, Sink, Source};

let src = Source::new(CompId(0), "inlet_source");
let snk = Sink::new(CompId(1), "outlet_sink");
```

---

## 2. `CycleCloser`

Ferme un cycle thermodynamique en boucle (cycle de Rankine, cycle frigorifique, pompe à chaleur) sans créer de redondance linéaire sur les bilans de débit massique et de composition.

- **Ports** : `in1`, `out1`.
- **Équations obligatoires** :
  - Égalité de pression : \\(p_{\text{out}} - p_{\text{in}} = 0\\)
  - Égalité d'enthalpie : \\(h_{\text{out}} - h_{\text{in}} = 0\\)
- **Pourquoi `MassFlowEquality` et `FluidEquality` sont omis ?**
  Dans une boucle fermée de \\(N\\) composants, les \\(N - 1\\) autres composants imposent déjà \\(m_1 = m_2 = \dots = m_N\\). Ajouter une \\(N\\)-ième égalité de masse rendrait le Jacobien singulier (rang \\(N - 1\\) pour \\(N\\) lignes). `CycleCloser` suit exactement la convention TESPy en n'imposant que \\(p\\) et \\(h\\).

```rust,noplayground
use tesrust::components::{CompId, CycleCloser};

let cycle = CycleCloser::new(CompId(0), "cycle");
```

---

## 3. `SubsystemInterface`

Point de couplage entre un sous-système modulaire et le réseau parent (équivalent de `tespy.components.subsystem.SubsystemInterface`).

- **Ports** : \\(n\\) entrées/sorties fluides (`in1..inN`, `out1..outN`), ainsi que des ports de puissance (`power_in*`/`power_out*`) et de chaleur (`heat_in*`/`heat_out*`).
- **Équations** :
  - `PressureEqualityConstraint` : \\(p_{\text{out},i} - p_{\text{in},i} = 0\\)
  - `EnthalpyEqualityConstraint` : \\(h_{\text{out},i} - h_{\text{in},i} = 0\\)
  - `PowerEqualityConstraint` : \\(E_{\text{power,out},i} - E_{\text{power,in},i} = 0\\)
  - `HeatEqualityConstraint` : \\(E_{\text{heat,out},i} - E_{\text{heat,in},i} = 0\\)
