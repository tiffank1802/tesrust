# Démarrage rapide

Ajoute `tesrust` dans `Cargo.toml` :

```toml
[dependencies]
tesrust = "0.1"
```

## Premier circuit : `Source → Pump → Sink`

```rust
use tesrust::components::{CompId, Pump, Sink, Source};
use tesrust::connections::{ConnId, Connection, ConnectionBase};
use tesrust::data::FluidComposition;
use tesrust::solver::{Network, Status};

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

assert_eq!(nw.solve("design").unwrap(), Status::Success);
```
