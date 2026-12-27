# Diagrammes P&ID & Courbes SVG (`tesrust::diagrams`)

`tesrust` génère directement des **schémas de circuits P&ID** et des **diagrammes thermodynamiques scientifiques (`log(p)–h` et `T–s`)** en pur Rust, sans aucune dépendance externe.

---

## 1. Méthodes disponibles sur `Network`

| Méthode | Format | Description |
|---|---|---|
| `nw.to_circuit_svg()` / `nw.export_circuit_svg(path)` | SVG P&ID | Schéma de circuit avec symboles normalisés ISO par composant (`Compressor`, `Turbine`, `Pump`, `Valve`, `HeatExchanger`, `Ejector`, `CycleCloser`, …) et conduites fléchées avec badges `(label, p)` |
| `nw.to_mermaid()` | Mermaid | `flowchart LR` annoté avec `(p, h)` sur chaque connexion |
| `nw.to_dot()` | Graphviz DOT | Export pour graphes complexes |
| `nw.to_ph_svg()` / `nw.export_ph_svg(path)` | SVG | Diagramme **\\(\log(p)\text{–}h\\)** avec courbe en cloche de saturation (`x=0`/`x=1`), point critique `CP`, iso-titres (`0.2, 0.4, 0.6, 0.8`), isothermes en zone diphasique et points du cycle fléchés |
| `nw.to_ts_svg()` / `nw.export_ts_svg(path)` | SVG | Diagramme **\\(T\text{–}s\\)** avec cloche de saturation, `CP`, iso-titres et paliers isobares |

---

## 2. Exemple complet (exports natifs pur Rust)

```rust,noplayground
// Après nw.solve("design")
nw.export_circuit_svg("circuit.svg").unwrap();
nw.export_ph_svg("cycle_ph.svg").unwrap();
nw.export_ts_svg("cycle_ts.svg").unwrap();
println!("{}", nw.to_mermaid());
```

---

## 3. Qualité publication avec **FluProDia** (`tools/plot_fluprodia.py`)

Pour obtenir des diagrammes **scientifiques et industriels complets** identiques à ceux de TESPy (isobares, isothermes, isentropes, iso-titres et courbes en cloche sur toute la carte du fluide), `tesrust` fournit le script passerelle **`tools/plot_fluprodia.py`** qui consomme directement l'export JSON de `tesrust` (`save_json`) ou une fixture TESPy :

```bash
# Avec uv (installe fluprodia, matplotlib et CoolProp à la volée)
uv run --with fluprodia --with matplotlib --with CoolProp \
  python3 tools/plot_fluprodia.py tools/fixtures/vc_design.json \
  --fluid R134a --out-dir book/src/assets --prefix vc
```

Le script génère automatiquement `vc_ph.svg` et `vc_ts.svg` via `fluprodia.FluidPropertyDiagram` en superposant les points d'état résolus par `tesrust`.
