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

## 2. Exemple complet

```rust,noplayground
// Après nw.solve("design")
nw.export_circuit_svg("circuit.svg").unwrap();
nw.export_ph_svg("cycle_ph.svg").unwrap();
nw.export_ts_svg("cycle_ts.svg").unwrap();
println!("{}", nw.to_mermaid());
```
