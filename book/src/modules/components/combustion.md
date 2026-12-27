# Combustion (`combustion`)

Équivalent de `tespy.components.combustion` (`CombustionChamber`, `DiabaticCombustionChamber`, `CombustionEngine`).

---

## 1. Stoechiométrie automatique (`parse_formula`, `CombustionGases`)

Le module `combustion` parse automatiquement les formules chimiques (formats CoolProp `C_{1}H_{4}` et `{C}_{1}{H}_{4}`) afin de calculer les coefficients stoechiométriques de combustion complète d'un hydrocarbure \\(\text{C}_n\text{H}_m\text{O}_k\\) :

$$\text{C}_n\text{H}_m\text{O}_k + \left(n + \frac{m}{4} - \frac{k}{2}\right) \text{O}_2 \longrightarrow n\,\text{CO}_2 + \frac{m}{2}\,\text{H}_2\text{O}$$

Il calcule ainsi la consommation d'oxygène, la production de \\(\text{CO}_2\\) et \\(\text{H}_2\text{O}\\), le pouvoir calorifique inférieur (LHV / PCI), l'excès d'air \\(\lambda\\) et la puissance thermique d'entrée \\(T_i = \dot{m}_{\text{fuel}} \cdot \text{LHV}\\).

---

## 2. `CombustionChamber` (Chambre de combustion adiabatique)

- **Ports** : `in1` (air/comburant), `in2` (combustible), `out1` (fumées).
- **Équations** :
  - Conservation de masse : \\(m_{\text{out}} - (m_1 + m_2) = 0\\)
  - Bilan stoechiométrique par espèce (`N2`, `O2`, `CO2`, `H2O`, combustibles)
  - Bilan énergétique adiabatique : \\(m_{\text{out}} h_{\text{out}} - m_1 h_1 - m_2 h_2 - T_i = 0\\) (en enthalpies sensibles par rapport à l'état de référence)
  - Égalité de pression : \\(p_{\text{out}} = p_1 = p_2\\)
- **Paramètres optionnels** : `lamb` (\\(\lambda\\), excès d'air), `ti` (puissance thermique combustible `W`).

---

## 3. `DiabaticCombustionChamber` (Chambre de combustion diabatique)

Étend `CombustionChamber` avec :
- rendement thermique de combustion \\(\eta\\) (pertes thermiques vers l'ambiance),
- pertes de charge `pr` sur la chambre.

---

## 4. `CombustionEngine` (Moteur à combustion interne / cogénération)

- **Ports** : `in1, in2` (eau de refroidissement circuit 1 & 2), `in3, in4` (air & combustible), `out1, out2` (sorties refroidissement), `out3` (gaz d'échappement).
- **Équations & courbes caractéristiques** : `TiPChar`, `Q1Char`, `Q2Char`, `QlossChar`, `Q1`, `Q2`.
