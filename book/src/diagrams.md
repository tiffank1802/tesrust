# Diagrammes P&ID & courbes thermodynamiques

`tesrust` génère **sans aucune dépendance externe** des schémas d'ingénierie et des diagrammes thermodynamiques directement depuis un `Network` résolu :

| Méthode | Format | Usage |
|---|---|---|
| `nw.to_circuit_svg()` / `nw.export_circuit_svg("circuit.svg")` | SVG (symboles P&ID) | Schéma de circuit avec symboles normalisés (`Compressor`, `Turbine`, `Pump`, `Valve`, `HeatExchanger`, `Ejector`, `CycleCloser`) et badges `(p)` sur les tuyauteries |
| `nw.to_mermaid()` | Mermaid `flowchart LR` | Documentation GitHub / mdBook |
| `nw.to_dot()` | Graphviz DOT | Grands réseaux industriels |
| `nw.to_ph_svg()` / `nw.export_ph_svg("ph.svg")` | SVG | Diagramme **log(p)–h** avec cloche de saturation |
| `nw.to_ts_svg()` / `nw.export_ts_svg("ts.svg")` | SVG | Diagramme **T–s** avec cloche de saturation |

```rust,editable
use tesrust::components::{CompId, Pump, Sink, Source};
use tesrust::connections::{ConnId, Connection, ConnectionBase};
use tesrust::data::FluidComposition;
use tesrust::solver::Network;

fn main() {
    let mut nw = Network::new();
    let src = nw.add_component(Source::new(CompId(0), "src"));
    let snk = nw.add_component(Sink::new(CompId(1), "snk"));
    let pu = nw.add_component(Pump::new(CompId(2), "pump"));

    let fl = FluidComposition::from_map(&[("water".into(), 1.0)]);
    let mut inc = Connection::new(ConnectionBase::new(
        ConnId(0), "inc", (src, "out1".into()), (pu, "in1".into()),
    ));
    inc.set_m(1.0);
    inc.set_p(100_000.0);
    inc.set_t(293.15);
    inc.base_mut().fluid = fl.clone();

    let mut outg = Connection::new(ConnectionBase::new(
        ConnId(1), "outg", (pu, "out1".into()), (snk, "in1".into()),
    ));
    outg.set_p(500_000.0);
    outg.base_mut().fluid = fl;

    nw.add_connection(inc);
    nw.add_connection(outg);
    if let Some(p) = nw.components[2].as_any_mut().downcast_mut::<Pump>() {
        p.set_eta_s(0.8);
    }
    nw.solve("design").unwrap();

    println!("{}", nw.to_mermaid());
    let _circuit_svg = nw.to_circuit_svg();
    let _ph_svg = nw.to_ph_svg();
}
```
