# Installation & CoolProp

## 1. Installation standard (100 % Rust pur)

Ajoute `tesrust` dans le `Cargo.toml` de ton projet :

```toml
[dependencies]
tesrust = "0.2"
```

Par défaut, la crate compile en Rust pur (sans bibliothèque C externe) en s'appuyant sur des crates matures de l'écosystème (`nalgebra`, `nalgebra-sparse`, `rsparse`, `petgraph`, `serde`, `serde_json`, `csv`, `thiserror`), et inclut trois backends fluides natifs : `IF97Backend` (eau/vapeur IAPWS-IF97 Régions 1, 2 & 4), `IncompressibleBackend` (eau, `MEG-40%`, `MPG-40%`, `TherminolVP1`) et `MockFluidBackend`, ainsi que les corrélations `LiBr–H₂O` (Pátek–Klomfar 2006).

---

## 2. Activer CoolProp (`--features coolprop`)

Pour obtenir la **parité numérique réelle avec TESPy `v0.11.4`** (écarts relatifs mesurés entre `10⁻¹⁰` et `10⁻¹³` sur les cycles eau et R134a), active la feature `coolprop` :

```toml
[dependencies]
tesrust = { version = "0.2", features = ["coolprop"] }
```

Cette feature lie dynamiquement la bibliothèque partagée C de CoolProp (`libCoolProp.dylib` sur macOS, `libCoolProp.so` sur Linux, `CoolProp.dll` sur Windows).

### Compiler `libCoolProp` depuis les sources (ex. macOS Apple Silicon `arm64`)

```bash
git clone --depth 1 --branch v8.1.0 --recursive https://github.com/CoolProp/CoolProp.git /tmp/CoolProp
cmake -S /tmp/CoolProp -B /tmp/CoolProp/build \
  -DCMAKE_OSX_ARCHITECTURES=arm64 \
  -DCOOLPROP_SHARED_LIBRARY=ON \
  -DCOOLPROP_STATIC_LIBRARY=OFF \
  -DCMAKE_BUILD_TYPE=Release
cmake --build /tmp/CoolProp/build -j 8
```

### Lancer les tests et exemples liés à CoolProp

```bash
RUSTFLAGS="-L /tmp/CoolProp/build -C link-arg=-Wl,-rpath,/tmp/CoolProp/build" \
  cargo test --features coolprop

RUSTFLAGS="-L /tmp/CoolProp/build -C link-arg=-Wl,-rpath,/tmp/CoolProp/build" \
  cargo run --example parity_report --features coolprop
```

---

## 3. Premier réseau minimal (`Source → Pump → Sink`)

```rust,noplayground
use tesrust::components::{CompId, CompVar, Pump, Sink, Source};
use tesrust::connections::{ConnId, Connection, ConnectionBase};
use tesrust::data::FluidComposition;
use tesrust::solver::{Network, Status};

fn main() {
    // Backend eau/vapeur IAPWS-IF97 en Rust pur (ou Network::coolprop() avec --features coolprop)
    let mut nw = Network::if97();

    let src = nw.add_component(Source::new(CompId(0), "src"));
    let snk = nw.add_component(Sink::new(CompId(1), "snk"));
    let pu  = nw.add_component(Pump::new(CompId(2), "pump"));

    let water = FluidComposition::from_map(&[("water".into(), 1.0)]);

    let mut inc = Connection::new(ConnectionBase::new(
        ConnId(0), "inc", (src, "out1".into()), (pu, "in1".into()),
    ));
    inc.set_m(1.0);        // 1 kg/s
    inc.set_p(100_000.0);  // 1 bar (Pa)
    inc.set_t(293.15);     // 20 °C (K)
    inc.base_mut().fluid = water.clone();

    let mut outg = Connection::new(ConnectionBase::new(
        ConnId(1), "outg", (pu, "out1".into()), (snk, "in1".into()),
    ));
    outg.set_p(500_000.0); // 5 bar (Pa)
    outg.base_mut().fluid = water;

    nw.add_connection(inc);
    nw.add_connection(outg);
    nw.components[2].as_any_mut().downcast_mut::<Pump>().unwrap().set_eta_s(0.8);

    let status = nw.solve("design").unwrap();
    assert_eq!(status, Status::Success);
    println!(
        "h_in = {:.3} kJ/kg | h_out = {:.3} kJ/kg | P_pump = {:.3} W",
        nw.connection(ConnId(0)).base().h / 1e3,
        nw.connection(ConnId(1)).base().h / 1e3,
        nw.components[2].comp_var_value(CompVar::Power),
    );
}
```

**Sortie vérifiée (`Network::if97()`) :**
```text
h_in = 84.012 kJ/kg | h_out = 84.513 kJ/kg | P_pump = 500.853 W
```
*(Avec `Network::coolprop()` : `h_in = 84.006 kJ/kg | h_out = 84.507 kJ/kg | P_pump = 500.853 W`.)*
