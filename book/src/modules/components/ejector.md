# Éjecteurs (`ejector` — extension `tesrust`)

Composant natif de `tesrust` (`src/components/ejector.rs`) intégrant **3 modèles thermodynamiques sélectionnables** via `EjectorModelKind`, directement utilisable dans un `Network` avec `CoolPropBackend` ou `MockFluidBackend`.

---

## 1. Ports et bilans communs

- **Ports** :
  - `in1` : flux primaire haute pression (*motive*, débit \\(m_m\\), état \\((p_m, h_m)\\))
  - `in2` : flux secondaire basse pression (*suction*, débit \\(m_s\\), état \\((p_s, h_s)\\))
  - `out1` : flux mélangé comprimé (*discharge*, débit \\(m_{\text{out}}\\), état \\((p_{\text{out}}, h_{\text{out}})\\))
- **Taux d'entraînement** : \\(w = \dfrac{m_s}{m_m}\\)
- **Équations obligatoires communes** :
  - Bilan de masse : \\(m_{\text{out}} - (m_m + m_s) = 0\\)
  - Bilan d'énergie adiabatique : \\(m_{\text{out}} h_{\text{out}} - (m_m h_m + m_s h_s) = 0\\)
  - Équation modèle (`EquationKey::EjectorModel`) : relie \\(p_{\text{out}}\\) à \\((p_m, h_m, p_s, h_s, w)\\) selon le modèle choisi.

---

## 2. Les 3 modèles thermodynamiques (`EjectorModelKind`)

### A. Modèle 1D HEM à pression constante (`Ejector::hem`)
Équilibre homogène diphasique, mélange à pression constante \\(p_s\\) (équations E1–E12) :
1. Détente dans la tuyère motrice : \\(h_1 = h_m - \eta_{\text{nozzle}} (h_m - h(p_s, s_m))\\), vitesse \\(u_m = \sqrt{2(h_m - h_1)}\\).
2. Mélange à pression constante : \\(u_{\text{mix}} = \eta_{\text{mix}} \dfrac{u_m}{1 + w}\\), enthalpie statique \\(h_{\text{mix}} = h_{\text{out}} - \dfrac{u_{\text{mix}}^2}{2}\\).
3. Diffuseur : \\(h_{\text{out},s} = h_{\text{mix}} + \eta_{\text{diffuser}} (h_{\text{out}} - h_{\text{mix}})\\), puis recherche de racine en \\(\ln p\\) sur \\(s(p_{\text{out}}, h_{\text{out},s}) = s(p_s, h_{\text{mix}})\\).

### B. Modèle 0D empirique Elbel & Hrnjak (`Ejector::elbel`)
Corrélation d'efficacité 0D écrite en **forme produit sans division** (évite toute singularité au dénominateur) :
$$\eta \cdot \left(h_m - h(p_{\text{out}}, s_m)\right) - w \cdot \left(h(p_{\text{out}}, s_s) - h_s\right) = 0$$
Accompagnée d'une **vérification de seconde loi** : \\((1 + w) s_{\text{out}} \ge s_m + w s_s\\).

### C. Modèle 1D Keenan (1950) / Huang (1999) (`Ejector::keenan_huang`)
Modèle gaz-dynamique 1D avec mélange à pression constante (\\(\phi_{\text{mix}}\\)), **choc normal supersonique** si \\(M_3 > 1\\) :
$$\frac{p_4}{p_s} = 1 + \frac{2\gamma}{\gamma + 1}(M_3^2 - 1), \qquad M_4^2 = \frac{1 + \frac{\gamma - 1}{2} M_3^2}{\gamma M_3^2 - \frac{\gamma - 1}{2}}$$
suivi de la recompression subsonique dans le diffuseur (\\(\eta_{\text{diffuser}}\\)) :
$$p_{\text{out}} = p_4 \left(1 + \eta_{\text{diffuser}} \frac{\gamma - 1}{2} M_4^2\right)^{\frac{\gamma}{\gamma - 1}}$$

---

## 3. Exemple d'utilisation

```rust,noplayground
use tesrust::components::{CompId, Ejector};

let ej_hem   = Ejector::hem(CompId(0), "ej_hem", 0.85, 0.85, 0.85);
let ej_elbel = Ejector::elbel(CompId(1), "ej_elbel", 0.25);
let ej_kh    = Ejector::keenan_huang(CompId(2), "ej_kh", 0.85, 0.85, 0.85, 1.33);
```
