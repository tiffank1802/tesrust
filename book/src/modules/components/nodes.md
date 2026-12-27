# Nœuds & Séparateurs (`nodes`)

Équivalent de `tespy.components.nodes` (`Merge`, `Splitter`, `Node`, `Separator`, `DropletSeparator`, `Drum`, `EquilibriumSeparator`).

---

## 1. `Merge` (Mélangeur \\(n \to 1\\))

- **Ports** : `in1..inN`, `out1`.
- **Équations** :
  - Masse totale : \\(m_{\text{out}} - \sum_{i=1}^n m_{\text{in},i} = 0\\)
  - Bilan de fluide (par espèce \\(j\\)) : \\(m_{\text{out}} x_{\text{out},j} - \sum_{i=1}^n m_{\text{in},i} x_{\text{in},i,j} = 0\\)
  - Bilan énergétique adiabatique : \\(m_{\text{out}} h_{\text{out}} - \sum_{i=1}^n m_{\text{in},i} h_{\text{in},i} = 0\\)
  - Égalité de pression : \\(p_{\text{out}} - p_{\text{in},i} = 0\\)

---

## 2. `Splitter` (Diviseur \\(1 \to n\\))

- **Ports** : `in1`, `out1..outN`.
- **Équations** :
  - Masse totale : \\(m_{\text{in}} - \sum_{k=1}^n m_{\text{out},k} = 0\\)
  - Égalité de composition, de pression et d'enthalpie entre l'entrée et chaque sortie.

---

## 3. `Node` (Nœud généralisé \\(n \to m\\))

Combine `Merge` et `Splitter` sur un nombre arbitraire d'entrées et de sorties avec pressions, enthalpies et compositions homogènes en sortie.

---

## 4. Séparateurs (`Separator`, `DropletSeparator`, `Drum`, `EquilibriumSeparator`)

| Composant | Ports | Séparation modélisée |
|---|---|---|
| **`Separator`** | `in1 → out1, out2` | Séparation de constituants chimiques (fractions massiques différentes entre `out1` et `out2`), même \\((p, h)\\). |
| **`DropletSeparator`** | `in1 → out1 (liq), out2 (vap)` | Séparation mécanique liquide/vapeur : `out1` à \\(x = 0\\) (liquide saturé), `out2` à \\(x = 1\\) (vapeur saturée) à pression constante. |
| **`Drum`** | `in1, in2 → out1 (liq), out2 (vap)` | Ballon séparateur de chaudière : mélange des entrées puis séparation liquide saturé (`out1`) / vapeur saturée (`out2`). |
| **`EquilibriumSeparator`** | `in1 → out1, out2` | Séparation à l'équilibre thermodynamique liquide-vapeur. |
