# Énergie, Convertisseurs & Bus (`energy`)

Équivalent de `tespy.components.power` et `tespy.components.heat` (`EnergyBus`, `PowerBus`, `PowerSource`, `PowerSink`, `HeatBus`, `HeatSource`, `HeatSink`, `Generator`, `Motor`).

---

## 1. Convertisseurs électromécaniques (`Generator`, `Motor`)

Relient deux connexions d'énergie (`power_in1 → power_out1`) avec un rendement constant ou caractéristique (`eta`) ou une perte fixe (`delta_power`).

| Composant | Équation de rendement (`eta_func`) | Équation de pertes (`delta_power_func`) |
|---|---|---|
| **`Generator`** | \\(E_{\text{out}} - \eta \cdot E_{\text{in}} = 0\\) | \\((E_{\text{in}} - E_{\text{out}}) - \Delta P = 0\\) |
| **`Motor`** | \\(E_{\text{out}} - \eta \cdot E_{\text{in}} = 0\\) | \\((E_{\text{in}} - E_{\text{out}}) - \Delta P = 0\\) |

---

## 2. Bus et frontières d'énergie (`PowerBus`, `HeatBus`, Sources & Sinks)

- **`PowerBus`** / **`HeatBus`** : somment les flux d'énergie entrants et sortants sur un nombre arbitraire de ports :
  $$\sum_{i} E_{\text{in},i} - \sum_{j} E_{\text{out},j} = 0$$
- **`PowerSource`** / **`PowerSink`** : frontières de puissance mécanique/électrique (`power_out1` / `power_in1`).
- **`HeatSource`** / **`HeatSink`** : frontières thermiques (`heat_out1` / `heat_in1`).
