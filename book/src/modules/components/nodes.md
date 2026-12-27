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

### Exemple de test (`Merge`)

```rust,noplayground
use tesrust::components::{CompId, Component, EquationKey, Merge};
use tesrust::connections::{ConnId, Connection, ConnectionBase};
use tesrust::data::FluidComposition;
use tesrust::fluid::MockFluidBackend;

let mut mg = Merge::new(CompId(0), "merge");
mg.base.inl = vec![ConnId(0), ConnId(1)];
mg.base.outl = vec![ConnId(2)];

let mk = |id, m, p, h| {
    let mut c = Connection::new(ConnectionBase::new(ConnId(id), "c", (CompId(0), "out1".into()), (CompId(1), "in1".into())));
    c.set_m(m); c.set_p(p); c.set_h(h);
    c.base_mut().fluid = FluidComposition::from_map(&[("water".into(), 1.0)]);
    c
};
// 1 kg/s @ 400 kJ/kg + 3 kg/s @ 200 kJ/kg -> 4 kg/s @ 250 kJ/kg
let conns = [mk(0, 1.0, 2e5, 400e3), mk(1, 3.0, 2e5, 200e3), mk(2, 4.0, 2e5, 250e3)];
let b = MockFluidBackend::new();
assert_eq!(mg.eval_residual(&EquationKey::FluidBalance, &conns, &b).unwrap(), 0.0);
assert_eq!(mg.eval_residual(&EquationKey::EnergyBalanceConstraints, &conns, &b).unwrap(), 0.0);
```

**Sortie vérifiée :**
```text
Merge (1+3 -> 4 kg/s, h_out=250kJ/kg) | r_mass = 0.00e0 | r_energy = 0.00e0
```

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
