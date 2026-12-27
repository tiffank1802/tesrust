# Diagrammes & schémas natifs

`Network` expose directement des méthodes d'export sans dépendance externe :

```rust
// Schéma de topologie Mermaid (rendu natif GitHub / mdBook)
let mermaid: String = nw.to_mermaid();

// Schéma Graphviz DOT
let dot: String = nw.to_dot();

// Courbes thermodynamiques en SVG (avec cloche de saturation si disponible)
nw.export_ph_svg("cycle_ph.svg")?;
nw.export_ts_svg("cycle_ts.svg")?;
```
