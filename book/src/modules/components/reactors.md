# Réacteurs électrochimiques (`reactors`)

Équivalent de `tespy.components.reactors` (`FuelCell`, `WaterElectrolyzer`).

---

## 1. `FuelCell` (Pile à combustible \\(\text{H}_2 / \text{O}_2\\))

Convertit chimiquement l'hydrogène et l'oxygène en électricité (\\(P < 0\\)) et en chaleur (circuit de refroidissement).

- **Ports** :
  - `in1` : entrée eau de refroidissement
  - `in2` : entrée \\(\text{O}_2\\)
  - `in3` : entrée \\(\text{H}_2\\)
  - `out1` : sortie eau de refroidissement
  - `out2` : sortie \\(\text{H}_2\text{O}\\) produite
- **Équations principales** :
  - Stoechiométrie de réaction (`ReactorMassFlow`) : \\(m_{\text{H2O}} = m_{\text{H2}} + m_{\text{O2}}\\) avec rapport molaire \\(2\,\text{H}_2 + \text{O}_2 \to 2\,\text{H}_2\text{O}\\).
  - Rendement électrique (`eta`) et énergie spécifique (`SpecificEnergy` : \\(e_0 = \Delta H_r / M_{\text{H2}}\\)).
  - Bilan thermique global entre puissance électrique produite, chaleur de réaction et circuit de refroidissement (`Heat`).

---

## 2. `WaterElectrolyzer` (Électrolyseur d'eau)

Processus inverse : consomme de la puissance électrique (\\(P > 0\\)) pour dissocier l'eau en \\(\text{H}_2\\) et \\(\text{O}_2\\).

- **Ports** :
  - `in1` : eau de refroidissement
  - `in2` : eau d'alimentation à électrolyser
  - `out1` : eau de refroidissement
  - `out2` : sortie \\(\text{O}_2\\)
  - `out3` : sortie \\(\text{H}_2\\)
- **Équation de rendement** (`eta`) :
  $$P \cdot \eta - m_{\text{H2}} \cdot e_0 = 0$$
- **Équations complémentaires** : `ReactorMassFlow`, `SpecificEnergy`, `Heat`, `GasTemperature`.
