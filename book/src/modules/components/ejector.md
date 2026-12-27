# Éjecteurs (`ejector` — extension `tesrust`)

Composant natif de `tesrust` (`src/components/ejector.rs`) intégrant **3 modèles thermodynamiques sélectionnables** via `EjectorModelKind`, un **mode prédictif basé sur la géométrie** (`EjectorGeometry` / `predict_point`), et une configuration de mélange avec vitesse secondaire (`MixingConfig`), utilisable avec `IF97Backend`, `CoolPropBackend` ou `MockFluidBackend`.

---

## 1. Hiérarchie des modèles

| Niveau | Modèle / Mode | Usage et limites |
|---|---|---|
| **0D** | `Ejector::elbel` (Elbel & Hrnjak 2008) | Corrélation d'efficacité globale en forme produit sans division ; rapide pour les bilans de cycle, mais dépend d'un \\(\eta\\) calibré. |
| **1D équilibre** | `Ejector::hem` (`HemConstantPressure`) | Détente, mélange à pression constante (avec \\(u_s\\) via `MixingConfig`) et diffuseur en propriétés d'équilibre (HEM). **Avertissement :** la condensation retardée hors équilibre n'est pas modélisée. |
| **1D choc + diffuseur** | `Ejector::keenan_huang` (`KeenanHuang1D`) | Célérité du son réelle à l'état statique mélangé, exposant pseudo-isentropique \\(\kappa = a^2 / (p v)\\) (Šarevski 2016, éq. 3.21), choc normal si \\(M_3 > 1\\) et diffuseur enthalpique \\(\eta_d\\) (Šarevski). Le champ `gamma` est conservé uniquement pour compatibilité API/IO. |
| **1D géométrique** | `Ejector::with_geometry` + `predict_point` | Résout \\(w\\), \\(p_{\text{out}}\\), \\(p_{\text{crit}}\\) et le régime (`Critical`, `Subcritical`, `Breakdown`) à partir de \\((A_t, A_{\text{mix}})\\) et de la contre-pression \\(p_{\text{back}}\\). |
| **CFD (futur)** | Hors périmètre `tesrust` | Nécessaire pour l'interaction choc / couche limite, la position optimale de tuyère et le fonctionnement hors design fin. |

---

## 2. Ports, bilans et résidus normalisés

- **Ports** :
  - `in1` : flux primaire haute pression (*motive*, débit \\(m_m\\), état \\((p_m, h_m)\\))
  - `in2` : flux secondaire basse pression (*suction*, débit \\(m_s\\), état \\((p_s, h_s)\\))
  - `out1` : flux mélangé comprimé (*discharge*, débit \\(m_{\text{out}}\\), état \\((p_{\text{out}}, h_{\text{out}})\\))
- **Taux d'entraînement** : \\(w = \dfrac{m_s}{m_m}\\) (`update_w_param()` met à jour `base.params["w"]`).
- **Identité fluide** : `in1` et `in2` doivent porter le même fluide (vérification insensible à la casse).
- **Équations et normalisation** :
  - Masse : \\(m_{\text{out}} - (m_m + m_s) = 0\\)
  - Énergie adiabatique : \\(m_{\text{out}} h_{\text{out}} - (m_m h_m + m_s h_s) = 0\\)
  - Modèle (`EquationKey::EjectorModel`) : \\(\ln(p_{\text{out}} / p_{\text{pred}})\\) pour `HemConstantPressure` et `KeenanHuang1D`, et \\(\dfrac{\eta(h_m - h(p_{\text{out}}, s_m)) - w(h(p_{\text{out}}, s_s) - h_s)}{\max(|h_m - h_s|, 10^3)}\\) pour `Elbel0D`.

---

## 3. Plages d'efficacité de la littérature (à calibrer)

Valeurs indicatives issues de **Šarevski (2016), ch. 3** (*Water (R718) Ejectors*) — **à calibrer** sur banc d'essai ou CFD, jamais considérées comme universelles :

| Coefficient | Plage littérature | Rôle |
|---|---|---|
| \\(\psi\\) (`psi_sec`, tuyères) | `0.92 – 0.98` | Coefficient de vitesse (\\(\eta = \psi^2 \approx 0.85\text{–}0.96\\) ; plus faible en diphasique). |
| \\(\eta_{mc}\\) (`eta_mix` / `phi_mix`) | `0.95 – 0.98` | Perte de quantité de mouvement dans la chambre de mélange. |
| \\(\eta_d\\) (`eta_diffuser`) | `0.60 – 0.80` | Efficacité enthalpique du diffuseur subsonique. |

> **Avertissement de validation (R718 datacenter) :** aucune donnée expérimentale publiée couvrant l'enveloppe visée (eau R718, évaporation 5–15 °C / 0.87–1.7 kPa, condensation 25–45 °C / 3.2–9.6 kPa) n'a été trouvée dans les références consultées (Besagni et al. 2016, Šarevski 2016, Šarevski & Šarevski 2014). Les cas de test vérifient la cohérence physique, la seconde loi et l'exemple analytique `docs/ejector_model.md` ; les benchmarks Huang (1999) et Elbel & Hrnjak (2008) restent marqués `#[ignore]` jusqu'à vérification des tableaux exacts.

---

## 4. Diagnostics (`EjectorPoint`)

- Pressions et enthalpie : `p_out`, `p_mix`, `p_crit`, `pressure_lift` (`p_out - p_s`), `h_out`.
- Vitesses et Mach (célérité du son réelle via `FluidBackend::sound_speed_ph`) : `u_motive`, `u_suction`, `u_mix`, `mach_nozzle_exit`, `mach_mix`, `mach_diffuser_inlet`.
- État diphasique : `x_nozzle_exit`, `rho_nozzle_exit`, `x_mix`, `rho_mix`.
- Seconde loi et rendement : `second_law_ok`, `s_gen_per_kg_motive`, `eta_elbel`.
- Géométrie et régime : `regime` (`Critical`, `Subcritical`, `Breakdown`), `m_motive`, `m_suction`, `a_ratio_mix_throat`, `a_ratio_nozzle_exit_throat`.
- Avertissements : `warning` (ex. `"HEM assumed; non-equilibrium condensation not modeled"`).

---

## 5. Exemple d'utilisation

```rust,noplayground
use tesrust::components::{CompId, Ejector, EjectorGeometry, MixingConfig};

let ej_hem = Ejector::hem(CompId(0), "ej_hem", 0.9, 0.95, 0.75)
    .with_mixing(MixingConfig::new(0.95, 0.85))
    .with_geometry(EjectorGeometry::new(1e-4, 1.5e-2));
let ej_elbel = Ejector::elbel(CompId(1), "ej_elbel", 0.25);
let ej_kh    = Ejector::keenan_huang(CompId(2), "ej_kh", 0.9, 0.95, 0.75, 1.33);
```
