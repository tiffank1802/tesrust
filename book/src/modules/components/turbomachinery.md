# Turbomachines (`turbomachinery`)

Équivalent de `tespy.components.turbomachinery` (`Pump`, `Compressor`, `Turbine`, `SteamTurbine`, `TurboCompressor`).

Toutes les turbomachines partagent :
- **Ports fluides** : `in1`, `out1` (plus port `power` optionnel).
- **Contraintes obligatoires** :
  - Masse : \\(m_{\text{in}} - m_{\text{out}} = 0\\)
  - Composition : \\(x_{\text{in},j} - x_{\text{out},j} = 0\\)
  - Bilan énergétique : \\(P - m_{\text{in}} (h_{\text{out}} - h_{\text{in}}) = 0\\) (variable interne `CompVar::Power`, convention TESPy : \\(P > 0\\) consommée par pompe/compresseur, \\(P < 0\\) produite par turbine).
- **Paramètres de pression optionnels** :
  - Rapport de pression `pr` : \\(p_{\text{out}} - pr \cdot p_{\text{in}} = 0\\)
  - Différence de pression `dp` : \\((p_{\text{in}} - p_{\text{out}}) - dp = 0\\)

---

## 1. `Pump` (Pompe)

Compression d'un fluide liquide (incompressible ou faiblement compressible).

- **Rendement isentropique** (`set_eta_s(eta_s)`) :
  $$(h_{\text{out}} - h_{\text{in}}) \cdot \eta_s - (h_{\text{out},s} - h_{\text{in}}) = 0$$
  où \\(h_{\text{out},s} = h(p_{\text{out}}, s(p_{\text{in}}, h_{\text{in}}))\\).
- **Courbes caractéristiques** : supporte `eta_s_char` et `flow_char` (`CharLine`).

```rust,noplayground
use tesrust::components::{CompId, Pump};

let mut pump = Pump::new(CompId(2), "feed_pump");
pump.set_eta_s(0.80);
```

---

## 2. `Compressor` (Compresseur)

Compression d'un gaz ou d'une vapeur.

- **Rendement isentropique** (`set_eta_s(eta_s)`) :
  $$(h_{\text{out}} - h_{\text{in}}) \cdot \eta_s - (h_{\text{out},s} - h_{\text{in}}) = 0$$
- **Rapport de pression** (`set_pr(pr)`) : \\(p_{\text{out}} - pr \cdot p_{\text{in}} = 0\\).

```rust,noplayground
use tesrust::components::{CompId, Compressor};

let mut comp = Compressor::new(CompId(1), "compressor");
comp.set_eta_s(0.80);
```

---

## 3. `Turbine` (Turbine)

Détente d'un gaz ou d'une vapeur produisant du travail mécanique (\\(P < 0\\), \\(h_{\text{out}} < h_{\text{in}}\\)).

- **Rendement isentropique** (`set_eta_s(eta_s)`) :
  $$(h_{\text{out}} - h_{\text{in}}) - \eta_s \cdot (h_{\text{out},s} - h_{\text{in}}) = 0$$
- **Rapport de pression** (`set_pr(pr)`).

```rust,noplayground
use tesrust::components::{CompId, Turbine};

let mut turb = Turbine::new(CompId(2), "steam_turbine");
turb.set_eta_s(0.85);
```

---

## 4. `SteamTurbine` (Turbine vapeur avec correction d'humidité)

Spécialisation de `Turbine` appliquant la **règle de Baumann** en détente humide (`EquationKey::EtaSWet`) :

$$\eta_{s,\text{wet}} = \eta_{s,\text{dry}} \cdot \frac{x_{\text{in}} + x_{\text{out}}}{2}$$

où \\(x_{\text{in}}, x_{\text{out}} \in [0, 1]\\) sont les titres vapeur en entrée et sortie (saturés à `1.0` en vapeur surchauffée).

---

## 5. `TurboCompressor` (Turbocompresseur à cartes 2D)

Compresseur piloté par **cartes caractéristiques 2D** (`CharMap`) en fonction du débit volumique réduit et de l'angle d'aubes directrices d'entrée (`igva`) :

- `EquationKey::CharMapEtaS` : rendement isentropique interpolé sur `char_map_eta_s`.
- `EquationKey::CharMapPr` : rapport de pression interpolé sur `char_map_pr`.
