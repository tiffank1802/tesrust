# tesrust

**tesrust** est un portage en Rust de [TESPy `v0.11.4`](https://github.com/oemof/tespy) pour la simulation de cycles thermodynamiques en régime permanent, sans dépendance externe par défaut et avec un backend optionnel **CoolProp** (`--features coolprop`).

## Ce que contient cette documentation

- **Démarrage rapide** : construire et résoudre un premier réseau en Rust.
- **CoolProp** : activer la parité numérique (`10⁻¹⁰` à `10⁻¹³`) avec TESPy `v0.11.4`.
- **Diagrammes & schémas** : générer des schémas Mermaid / Graphviz DOT et des courbes `log(p)-h` / `T-s` en SVG directement depuis `Network`.
- **Exemples complets** : cycle frigorifique R134a en boucle fermée, et modélisation d'éjecteurs (`HEM 1D`, `Elbel 0D`, `Keenan/Huang 1D`).
