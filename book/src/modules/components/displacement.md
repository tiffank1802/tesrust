# Machines volumétriques (`displacementmachinery`)

Équivalent de `tespy.components.displacementmachinery` (`DisplacementMachine`, `PolynomialCompressor`, `PolynomialCompressorWithCooling`).

---

## 1. `DisplacementMachine`

Modèle de base pour compresseurs volumétriques (piston, vis, scroll) intégrant :
- **Dissipation thermique vers l'ambiance** (`EnergyBalanceGroup`) :
  $$P \cdot (1 - f_{Q,\text{diss}}) - m_{\text{in}} (h_{\text{out}} - h_{\text{in}}) = 0$$
- **Rendement volumétrique** (`EtaVolGroup` / `EtaVolFrequencyGroup`) reliant débit massique \\(m\\), volume balayé \\(V_{\text{disp}}\\), vitesse de rotation \\(n\\) (tr/min) ou fréquence \\(f\\) (Hz), et volume massique à l'aspiration \\(v_{\text{in}}\\) :
  $$m - \eta_{\text{vol}} \cdot \frac{V_{\text{disp}} \cdot f}{v_{\text{in}}} = 0$$
- **Rendement isentropique** (`EtaSGroup`).

---

## 2. `PolynomialCompressor` (Norme EN 12900)

Modélise les compresseurs frigorifiques décrits par les **polynômes constructeurs à 10 coefficients (EN 12900)** \\(c_0 \dots c_9\\) en fonction des températures d'évaporation \\(T_e\\) et de condensation \\(T_c\\) :

$$Y(T_e, T_c) = c_0 + c_1 T_e + c_2 T_c + c_3 T_e^2 + c_4 T_e T_c + c_5 T_c^2 + c_6 T_e^3 + c_7 T_e^2 T_c + c_8 T_e T_c^2 + c_9 T_c^3$$

Équations dédiées :
- `EtaSPolyGroup` (rendement isentropique issu du polynôme de puissance électrique),
- `EtaVolPolyGroup` / `EtaVolPolyFrequencyGroup` (rendement volumétrique issu du polynôme de puissance frigorifique ou de débit massique).

---

## 3. `PolynomialCompressorWithCooling`

Étend `PolynomialCompressor` avec un flux de refroidissement actif (enveloppe ou huile) évacuant la chaleur dissipée vers un circuit secondaire au lieu de l'ambiance.
