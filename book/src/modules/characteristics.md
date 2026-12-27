# Courbes & Cartes caractéristiques (`tesrust::characteristics`)

Équivalent de `tespy.tools.characteristics` (`CharLine`, `CharMap`).

Les caractéristiques permettent de modéliser le comportement **hors-design (*offdesign*)** des composants (rendement d'une pompe en fonction du débit, courbe de pression d'un turbocompresseur, facteur \\(UA\\) d'un échangeur).

---

## 1. `CharLine` (Interpolation linéaire 1D)

Représente une courbe discrète \\((x_i, y_i)\\) triée en \\(x\\) avec interpolation linéaire par morceaux (recherche dichotomique équivalente à `numpy.searchsorted`).

- **`extrapolate = false`** (défaut) : saturation (*clamp*) aux bornes \\(y_0\\) et \\(y_{n-1}\\).
- **`extrapolate = true`** : extrapolation linéaire au-delà des bornes (recommandée pour le solveur de Newton afin que la dérivée ne devienne pas nulle en dehors de la table).

```rust,noplayground
use tesrust::characteristics::CharLine;

let line = CharLine::new(vec![0.0, 0.5, 1.0], vec![0.60, 0.82, 0.78], true).unwrap();
let y = line.evaluate(0.75).unwrap(); // 0.80
```

---

## 2. `CharMap` (Interpolation bilinéaire 2D)

Représente une surface \\(z(x, y)\\) utilisée notamment par `TurboCompressor` (`char_map_eta_s`, `char_map_pr`), avec interpolation bilinéaire et gestion identique du mode `clamp` / `extrapolate`.
