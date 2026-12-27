# Introduction à `tesrust`

**`tesrust`** est un portage idiomatique en Rust de [**TESPy `v0.11.4`**](https://github.com/oemof/tespy) (*Thermal Engineering Systems in Python*, licence MIT © Francesco Witte) pour la simulation en régime permanent de centrales thermiques, pompes à chaleur, cycles frigorifiques, systèmes à combustion, réacteurs électrochimiques et cycles à éjecteurs.

---

## Philosophie et correspondance avec TESPy

`tesrust` suit la même modélisation orientée graphe et équations que TESPy :

1. Un **réseau (`Network`)** rassemble des **composants (`Component`)** reliés par des **connexions (`Connection`, `PowerConnection`, `HeatConnection`, `HAConnection`)**.
2. Chaque connexion porte les variables d'état thermodynamique fondamentales : débit massique \\(m\\), pression \\(p\\), enthalpie spécifique \\(h\\) et composition massique du fluide.
3. Chaque composant fournit un ensemble d'**équations résiduelles** (bilans de masse, d'énergie, de fluide, rendement isentropique, transfert thermique \\(UA\\), rapports de pression, stoechiométrie, modèles d'éjecteur…).
4. Le **solveur** pré-résout les équations structurelles, propage les valeurs de départ, décompose le système en blocs (Dulmage–Mendelsohn) et résout le système non linéaire par méthode de Newton amortie avec *line search*.

| Module TESPy (Python) | Module `tesrust` (Rust) | Rôle |
|---|---|---|
| `tespy.networks` | `tesrust::solver`, `tesrust::io` | Conteneur `Network`, pipeline de résolution, sérialisation JSON/CSV |
| `tespy.connections` | `tesrust::connections` | `Connection`, `PowerConnection`, `HeatConnection`, `HAConnection`, `Ref` |
| `tespy.components` | `tesrust::components` | 49+ composants TESPy (`v0.11.4` + `Absorber`/`Desorber` `v0.12`) + `Ejector` (HEM, Elbel 0D, Keenan/Huang) |
| `tespy.tools.fluid_properties` | `tesrust::fluid` | Trait `FluidBackend`, `IF97Backend`, `IncompressibleBackend`, `MockFluidBackend`, `CoolPropBackend`, `MixingRule` |
| `tespy.tools.units` | `tesrust::units` | `Units`, `SI_UNITS`, `Quantity` |
| `tespy.tools.characteristics` | `tesrust::characteristics` | `CharLine` (1D), `CharMap` (2D), courbes par défaut |
| `tespy.tools.optimization` | `tesrust::optimization`, `tesrust::fitting` | `OptimizationProblem`, `Bounds`, `Constraint`, `fit_least_squares` |
| `exerpy` | `tesrust::exergy` | `ReferenceState`, `analyze_exergy` (exergie physique et destruction par composant) |
| *FluProDia / schémas* | `tesrust::diagrams` | Schémas P&ID SVG, Mermaid, DOT, diagrammes `log(p)-h` et `T-s` + pont FluProDia |

---

## Différences architecturales idiomatiques Rust

Pour rester sûr mémoire, rapide et maintenable en s'appuyant sur des crates Rust éprouvées (`nalgebra`, `nalgebra-sparse`, `rsparse`, `petgraph`, `serde`, `serde_json`, `csv`, `thiserror`), `tesrust` applique trois adaptations par rapport à la version Python :

- **Composition au lieu de l'héritage** : chaque composant embarque une structure `ComponentBase` (ports, paramètres, identifiant) et implémente le trait `Component`.
- **Graphe indexé par handles** : `Network` détient les composants et connexions dans des `Vec`, référencés par `CompId(usize)` et `ConnId(usize)`.
- **Descripteurs d'équations typés** : les équations sont identifiées par l'enum `EquationKey` et évaluées par `Component::eval_residual(...)` et `Component::dependents(...)`, évitant toute capture de closures auto-référentielles.
