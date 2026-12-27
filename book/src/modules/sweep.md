# Balayages paramétriques parallèles (`tesrust::sweep`)

Le module `tesrust::sweep` permet d'évaluer en parallèle (via `rayon`) des grilles 1D et 2D de points de fonctionnement avec **redémarrage à chaud (*warm start*)** à l'intérieur de chaque bloc et **reconstruction automatique** après tout point non convergé.

---

## 1. Principe de fonctionnement

Contrairement à une boucle séquentielle classique où chaque point repart à froid ou partage un état unique :

- Les valeurs d'entrée sont découpées en *chunks* traités en parallèle par `rayon`.
- Chaque *chunk* construit son propre `Network` via `build()` : `Network` n'a pas besoin d'être `Send` et il n'y a **aucun état partagé** entre threads.
- À l'intérieur d'un *chunk*, `Network::solve()` réutilise automatiquement les valeurs convergées des variables libres du point précédent (tout en re-propageant les pressions et en ré-ancrant les enthalpies dérivées `T`/`v`/`x`).
- Si un point échoue ou sort du domaine thermodynamique, le *chunk* reconstruit `nw = build()` avant de passer au point suivant afin de ne jamais propager un état divergé.
- L'ordre de sortie est strictement identique à l'ordre d'entrée (`Vec<Option<T>>` ou `Vec<Vec<Option<T>>>`).

---

## 2. API disponible

| Fonction | Usage |
|---|---|
| `sweep(values, chunk, build, apply, extract)` | Balayage 1D parallèle en mode `"design"` |
| `sweep_mode(values, chunk, mode, build, apply, extract)` | Balayage 1D parallèle en mode `"design"` ou `"offdesign"` |
| `sweep_2d(xs, ys, mode, build, apply, extract)` | Balayage 2D parallèle `xs × ys` (chaque ligne `x` balaye `ys` à chaud) |
| `sweep_sequential_cold` / `sweep_sequential_warm` / `sweep_parallel_cold` | Variantes de référence pour validation et benchmark |

### Exemple 1D (`IF97` pur Rust)

```rust,noplayground
use tesrust::components::{CompId, CompVar, CycleCloser, Pump, SimpleHeatExchanger, Turbine};
use tesrust::connections::{ConnId, Connection, ConnectionBase};
use tesrust::data::FluidComposition;
use tesrust::solver::Network;
use tesrust::sweep::sweep;

let pressures: Vec<f64> = (20..=100).step_by(2).map(|p| p as f64 * 1e5).collect();

let powers: Vec<Option<f64>> = sweep(
    &pressures,
    8,
    || build_rankine_if97(),
    |nw, p| nw.connection_mut(ConnId(0)).set_p(p),
    |nw| nw.components[2].comp_var_value(CompVar::Power),
);
```

### Exemple 2D (carte `(p_chaudière, T_vapeur)`)

```rust,noplayground
use tesrust::sweep::sweep_2d;

let pressures = [30e5, 50e5, 70e5, 90e5];
let temps = [673.15, 723.15, 773.15, 823.15];

let map = sweep_2d(
    &pressures,
    &temps,
    "design",
    || build_rankine_if97(),
    |nw, p, t| {
        nw.connection_mut(ConnId(0)).set_p(p);
        nw.connection_mut(ConnId(1)).set_t(t);
    },
    |nw| nw.components[2].comp_var_value(CompVar::Power),
);
```

---

## 3. Sécurité multi-thread avec CoolProp

`CoolPropBackend` (`--features coolprop`) utilise des handles `AbstractState` persistants protégés individuellement par `Arc<Mutex<c_long>>`. L'exécution parallèle via `sweep()` est validée contre **CoolProp `>= 8.x`** (testé sur `v8.1.0`, où les bibliothèques globales utilisent `std::once_flag`, `handle_manager` un mutex `ASLib_mutex`, et `HAPropsSI` des caches `thread_local`).

> Ne pas utiliser de balayages parallèles avec une bibliothèque `libCoolProp` antérieure à `8.0`.

---

## 4. Performances mesurées (`--release`, 10 threads `rayon`, `N = 200`, `chunk = 20`)

Reproductible via `cargo run --release --features coolprop --example sweep_bench` :

| Cas de test | Séq. froid | Séq. chaud | Par. froid | Par. chaud | Gain total | Écart max vs séq. froid |
|---|---:|---:|---:|---:|---:|---:|
| `IF97` Clausius–Rankine (`p` 20→100 bar) | `14.33 ms` | `9.90 ms` (`1.45×`) | `2.52 ms` (`5.68×`) | **`2.30 ms`** | **`6.23×`** | `1.45e-14` |
| `IF97` Échangeur couplé 2-faces (`T_hot`) | `30.28 ms` | `20.22 ms` (`1.50×`) | `4.53 ms` (`6.68×`) | **`3.86 ms`** | **`7.84×`** | `1.22e-14` |
| `CoolProp v8.1.0` Cycle R134a (`p_cond` 8→18 bar) | `41.48 ms` | `28.66 ms` (`1.45×`) | `13.15 ms` (`3.15×`) | **`7.61 ms`** | **`5.45×`** | `1.90e-10` |

*(Avant le passage de `CoolPropBackend` aux handles `AbstractState` persistants, le même balayage CoolProp 200 points prenait `377.15 ms` en séquentiel froid et `114.04 ms` en parallèle chaud — soit un gain cumulé de **×49.6**.)*
