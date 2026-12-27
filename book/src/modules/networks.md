# Réseaux & Solveur (`tesrust::solver`, `tesrust::io`)

Équivalent de `tespy.networks.Network` et `tespy.networks.solver`.

---

## 1. Construction d'un `Network`

Un `Network` stocke :
- `components: Vec<Box<dyn Component>>` — tous les composants du circuit (indexés par `CompId`),
- `connections: Vec<Connection>` — toutes les liaisons fluides entre ports (indexées par `ConnId`),
- `refs: Vec<(ConnId, Ref)>` — références design/offdesign,
- `backend: Box<dyn FluidBackend>` — backend thermodynamique (`MockFluidBackend` par défaut, ou `CoolPropBackend`),
- `status: Status` — code de sortie de la dernière résolution.

### Constructeurs et méthodes principales

| Méthode | Description |
|---|---|
| `Network::new()` | Crée un réseau avec `MockFluidBackend` |
| `Network::with_backend(Box<dyn FluidBackend>)` | Crée un réseau avec un backend personnalisé (ex. `CoolPropBackend::new()`) |
| `add_component(comp)` | Ajoute un composant typé et retourne son `CompId` |
| `add_boxed_component(Box<dyn Component>)` | Ajoute un composant dynamique (utilisé par l'import JSON) |
| `add_connection(conn)` | Enregistre la connexion et lie automatiquement les ports `in*` / `out*` des composants |
| `add_ref(target, Ref)` | Enregistre une référence `target = ref_conn * factor + delta` |
| `solve(mode)` | Lance le pipeline de résolution (`"design"` ou `"offdesign"`) et retourne `Result<Status>` |

---

## 2. Pipeline de résolution (`Network::solve`)

L'appel à `nw.solve("design")` exécute 6 étapes dans l'ordre exact de TESPy :

1. **Vérification topologique (`check_topology`)** : contrôle que chaque connexion pointe vers des composants existants et que les ports sont raccordés.
2. **Graphe de structure (`StructureGraph::build`)** : inventorie les variables de connexions `(ConnId, Quantity)` et les équations actives de chaque composant.
3. **Pré-résolution à point fixe (`presolve`)** :
   - propage bidirectionnellement les débits massiques (`MassFlowEquality`),
   - propage bidirectionnellement les pressions à travers les égalités (`CycleCloser`, `PressureEquality`) et les rapports de pression (`PressureRatio` : \\(p_{\text{out}} = pr \cdot p_{\text{in}}\\)),
   - ancre l'enthalpie \\(h\\) dès que \\(p\\) et une spécification d'état (`T`, `v`, `x`, `td_dew`, `td_bubble`) sont connus,
   - propage bidirectionnellement les enthalpies à travers les égalités isenthalpiques (`Valve`, `CycleCloser`),
   - applique les références `Ref`.
4. **Valeurs de départ à 3 niveaux** : valeur spécifiée → valeur propagée au `presolve` → défaut physique (`m = 1.0 kg/s`, `p = 1e5 Pa`, `h = 300 kJ/kg`, `P = 0 W`, `Q = 0 W`).
5. **Décomposition & Newton (`solver::decompose`, `solver::newton`)** :
   - Décomposition en blocs fortement connexes par couplage biparti maximal (**Dulmage–Mendelsohn**, `dulmage_mendelsohn` + `BlockDriver`).
   - Solveur de Newton (`newton_solve`) avec Jacobien par différences finies, détection stricte des `NaN`, *line search* par backtracking, sauvetage en cas de Jacobien singulier et mémorisation du meilleur état atteint.
6. **Écriture des résultats & statut** : les valeurs convergées sont écrites dans les connexions et variables de composants (`CompVar::Power`, `CompVar::Heat`).

---

## 3. Codes de statut (`Status`)

| Variante Rust | Code TESPy | Signification |
|---|---|---|
| `Status::Success` | `0` | Convergence atteinte (\\(\\|r\\|_\infty < \text{tol}\\)) |
| `Status::SuccessWithWarnings` | `1` | Convergence avec avertissements (bornes) |
| `Status::NonConvergence` | `2` | Absence de convergence / nombre maximal d'itérations |
| `Status::SingularJacobian` | `3` | Jacobien singulier (système redondant ou hors domaine) |
| `Status::UnderDetermined` | `11` | Moins d'équations que d'inconnues |
| `Status::OverDetermined` | `12` | Plus d'équations que d'inconnues |
| `Status::Paused` | `20` | Résolution interrompue sur un bloc |

---

## 4. Sérialisation, Export & Schéma (`tesrust::io`)

`tesrust::io` implémente un moteur JSON autonome (sans dépendance `serde`) compatible avec le contrat `tespy-io` :

| Fonction | Équivalent TESPy | Description |
|---|---|---|
| `export_network(&nw)` | `nw.export()` | Produit un `Json` structuré (`meta`, `Network`, `Component`, `Connection`) avec `component_order` préservant l'ordre d'insertion |
| `save_json(&nw, Some("out.json"))` | `nw.save()` | Sérialise le réseau en JSON formaté et l'écrit optionnellement sur disque |
| `save_csv(&nw, "results.csv")` | `nw.save_csv()` | Exporte le tableau des connexions `(label, m, p, h, T)` en CSV |
| `network_from_dict(&json)` | `Network.from_dict()` | Reconstruit un `Network` complet à partir d'un objet `Json` |
| `network_from_json("model.json")` | `Network.from_json()` | Lit un fichier JSON et reconstruit le `Network` |
| `network_schema()` | `tools/schema.py` | Retourne le JSON Schema du format d'export réseau |
| `port_schema("HeatExchanger")` | `Component.port_schema()` | Retourne le schéma des ports d'entrée/sortie d'une classe de composant |

```rust,noplayground
use tesrust::io::{export_network, network_from_dict, save_csv};

let exported = export_network(&nw);
let restored = network_from_dict(&exported).unwrap();
save_csv(&nw, "results.csv").unwrap();
```
