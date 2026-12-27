# Utiliser CoolProp

Par défaut, `tesrust` utilise `MockFluidBackend` (zéro dépendance). Pour utiliser les propriétés thermodynamiques réelles de **CoolProp** :

```toml
[dependencies]
tesrust = { version = "0.1", features = ["coolprop"] }
```

Indique au linker l'emplacement de `libCoolProp` (`.dylib` sur macOS, `.so` sur Linux, `.dll` sur Windows) :

```bash
RUSTFLAGS="-L /chemin/vers/CoolProp/build -C link-arg=-Wl,-rpath,/chemin/vers/CoolProp/build" \
  cargo run --example parity_report --features coolprop
```

Puis initialise le réseau avec `CoolPropBackend` :

```rust
use tesrust::fluid::CoolPropBackend;
use tesrust::solver::Network;

let mut nw = Network::with_backend(Box::new(CoolPropBackend::new()));
```
