# tesrust — Directives d'implémentation (Phase 1+)

Ce document fixe les directives techniques et l'ordre d'exécution à respecter pour le portage de TESPy `v0.11.4` en Rust, suite à l'audit de Phase 0 (`ARCHITECTURE.md` et `PARITY.md`).

---

## 1. Validation de la Phase 0 & prérequis

- L'architecture globale (`ARCHITECTURE.md`) et l'inventaire (`PARITY.md`) sont validés : crate unique pour les Phases 1–3, parité numérique stricte sur TESPy `v0.11.4`, stratégie de validation par *golden fixtures* JSON.
- **Vérification de l'environnement avant tout code Rust** : vérifier la disponibilité de `rustc`, `cargo` et de la bibliothèque C `CoolProp` (`libCoolProp` + headers). Ne pas écrire de code Rust « à l'aveugle » sans compilation et exécution de `cargo test`.
- **Licence & attribution** : inclure dès le premier commit de code le fichier `LICENSE` (MIT) avec l'attribution à TESPy (`v0.11.4`, © Francesco Witte).

---

## 2. Architecture idiomatique Rust (éviter le portage objet Python 1:1)

Les propositions de `ARCHITECTURE.md` §4.1–4.2 doivent être adaptées pour rester idiomatiques en Rust et éviter les conflits avec le *borrow checker* :

- **Pas de closures `Box<dyn Fn>` auto-référentielles** dans `Equation` / `Parameter` : utiliser des **descripteurs d'équations légers** (enums ou clés `EquationKey`) évalués par des méthodes sur le trait `Component` (`eval_residual`, `dependents`, `eval_deriv`, `fill_structure_matrix`).
- **Composition plutôt qu'héritage** : remplacer la classe mère Python `Component` par une struct `ComponentBase` embarquée dans chaque composant + un trait `Component` fin.
- **Graphe indexé par handles** : `Network` possède les `Connection`s et `Component`s dans des `Vec` (référencés par `ConnId(usize)` / `CompId(usize)`). Éviter les `Rc<RefCell<...>>` généralisés.

---

## 3. Backend fluide (`FluidBackend`) & FFI CoolProp

- Conserver l'abstraction `FluidBackend` isolée derrière un trait.
- Encapsuler CoolProp derrière une couche FFI minimale et sûre, en garantissant la **thread-safety** (ne pas partager un `AbstractState` CoolProp entre threads sans synchronisation, ou utiliser des instances *thread-local*).
- Implémenter dès la Phase 1 un **`MockFluidBackend`** déterministe (ex. gaz parfait analytique) pour tester le solveur, la décomposition et les équations en isolation rapide, en complément des tests d'intégration CoolProp.

---

## 4. Solveur & parité numérique

- Utiliser une crate d'algèbre linéaire creuse **pure Rust** (ex. `faer` ou `nalgebra-sparse`) afin d'éviter d'ajouter des dépendances C (comme SuiteSparse) en plus de CoolProp.
- Reproduire **exactement** :
  - les constantes de `global_vars.py`,
  - les pas de dérivation numérique (`0.1`, `0.01`, `1e-5`),
  - l'ordre de décomposition Dulmage–Mendelsohn et la classification des blocs,
  - la hiérarchie d'escalade du `BlockDriver`,
  - les codes de statut (`0, 1, 2, 3, 11, 12, 20`).

---

## 5. Ordre d'exécution strict pour la Phase 1 (*vertical slice*)

1. **Fixtures golden** : implémenter `tools/gen_reference.py` et `tools/fixture_schema.json` (sur la base de `tools/_probe_vc.py`), puis générer :
   - un cas minimal `Source → Pump → Sink`,
   - le cycle de compression de vapeur complet en `design` et `offdesign`,
   - des fixtures unitaires d'évaluation d'équations par composant.
2. **Socle de la crate** : initialiser `Cargo.toml` et implémenter `units`, `characteristics` (avec `char_lines.json` / `char_maps.json` vendorisés), `data` et `fluid`.
3. **Premier *vertical slice* bout-en-bout** : implémenter le pipeline complet du solveur (`StructureGraph`, `_presolve`, démarrage en 3 niveaux, `BlockDriver` + Newton) avec uniquement `Source`, `Sink`, `Pump` et `Connection`, et faire passer la première fixture avant d'implémenter le reste.
4. **Complétion Phase 1** : ajouter `CycleCloser`, `Compressor`, `Turbine`, `Valve`, `Pipe`, `SimpleHeatExchanger`, `PowerConnection`, `HeatConnection` et `Ref` (offdesign), puis valider la parité sur le cycle frigorifique complet.

---

## 6. Critères de fin de Phase 1 (Definition of Done)

Ne pas passer à la Phase 2 tant que :
- toutes les fixtures Phase 1 passent dans la tolérance cible (`1e-6` relatif, ou plus strict selon la convergence TESPy),
- `cargo fmt --check`, `cargo clippy -- -D warnings` et `cargo test` sont 100 % verts.
