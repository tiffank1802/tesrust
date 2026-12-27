# Échangeurs de chaleur & Solaire (`heat_exchangers`, `solar`)

Équivalent de `tespy.components.heat_exchangers`.

---

## 1. `SimpleHeatExchanger` (Échangeur à un seul côté fluide)

Utilisé lorsqu'un seul fluide est modélisé explicitement (ex. condenseur ou évaporateur de cycle simplifié, chaudière).

- **Ports** : `in1`, `out1` (plus port `heat` optionnel).
- **Équations** :
  - Masse : \\(m_{\text{in}} - m_{\text{out}} = 0\\)
  - Fluide : \\(x_{\text{in},j} - x_{\text{out},j} = 0\\)
  - Bilan énergétique : \\(Q - m_{\text{in}} (h_{\text{out}} - h_{\text{in}}) = 0\\) (`CompVar::Heat`, \\(Q > 0\\) apporté au fluide, \\(Q < 0\\) cédé par le fluide)
  - Rapport de pression (optionnel `set_pr`) : \\(p_{\text{out}} - pr \cdot p_{\text{in}} = 0\\)

---

## 2. `HeatExchanger` (Échangeur contre-courant deux fluides)

- **Ports** : côté chaud `in1 → out1`, côté froid `in2 → out2`.
- **Équations obligatoires** :
  - Conservation de masse et composition sur chaque côté (1 et 2).
  - Bilan énergétique couplé (`EnergyBalanceConstraints`) :
    $$m_1 (h_{\text{out},1} - h_{\text{in},1}) + m_2 (h_{\text{out},2} - h_{\text{in},2}) = 0$$
- **Équations thermiques optionnelles** :
  - **Transfert thermique `UA`** (avec `smoothed_lmtd`, fidèle à TESPy pour éviter la singularité quand \\(\Delta T_u = \Delta T_l\\)) :
    $$m_1 (h_{\text{out},1} - h_{\text{in},1}) + UA \cdot \Delta T_{\text{lm}} = 0$$
  - **Pincements terminaux** :
    - `TtdU` : \\(ttd_u - (T_{\text{in},1} - T_{\text{out},2}) = 0\\)
    - `TtdL` : \\(ttd_l - (T_{\text{out},1} - T_{\text{in},2}) = 0\\)
    - `TtdMin` : \\(ttd_{\min} - \min(ttd_u, ttd_l) = 0\\)
  - **Pertes de charge** : `pr1`, `pr2`, `dp1`, `dp2`.

---

## 3. Variantes spécialisées deux fluides

| Composant | Particularité par rapport à `HeatExchanger` |
|---|---|
| **`Condenser`** | Côté chaud en condensation : \\(ttd_u\\) calculé par rapport à \\(T_{\text{sat}}(p_{\text{in},1})\\) ; support du sous-refroidissement (`subcooling`). |
| **`Desuperheater`** | Sortie côté chaud saturée (`x = 1` ou désurchauffe contrôlée). |
| **`ParallelFlowHeatExchanger`** | Écoulement **co-courant** : \\(\Delta T_u = T_{\text{in},1} - T_{\text{in},2}\\), \\(\Delta T_l = T_{\text{out},1} - T_{\text{out},2}\\). |
| **`NTUHeatExchanger`** | Méthode **\\(\varepsilon\text{–NTU}\\)** avec arrangements sélectionnables (contre-courant, co-courant, calandre-tubes) utilisant `FluidBackend::cp_pt`. |
| **`SectionedHeatExchanger`** | Discrétisation en \\(N\\) sections d'enthalpie égale pour capturer les changements de phase (`lmtd_per_section`). |
| **`MovingBoundaryHeatExchanger`** | Discrétisation à frontières mobiles (liquide / diphasique / vapeur) pour les condenseurs et évaporateurs multi-zones. |

---

## 4. Collecteurs solaires (`solar`)

- **`SolarCollector`** : bilan d'irradiance solaire absorptivité/pertes thermiques :
  $$Q - A \cdot \left[\eta_{\text{opt}} E - l_1 (T_m - T_{\text{amb}}) - l_2 (T_m - T_{\text{amb}})^2\right] = 0$$
- **`ParabolicTrough`** : collecteur cylindro-parabolique avec facteur d'angle d'incidence (IAM), concentration optique et pertes radiatives/convectives (`SolarParams`).
