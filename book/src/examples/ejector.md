# Éjecteurs (`HEM 1D`, `Elbel 0D`, `Keenan/Huang 1D`)

`tesrust` intègre le composant `Ejector` avec 3 modèles thermodynamiques sélectionnables :

```rust
use tesrust::components::{CompId, Ejector};

// 1. Modèle 1D HEM à pression constante (équations E1-E12)
let ej_hem = Ejector::hem(CompId(0), "ej_hem", 0.85, 0.85, 0.85);

// 2. Modèle 0D empirique Elbel & Hrnjak (2008)
let ej_elbel = Ejector::elbel(CompId(1), "ej_elbel", 0.25);

// 3. Modèle 1D Keenan (1950) / Huang (1999) avec choc normal
let ej_kh = Ejector::keenan_huang(CompId(2), "ej_kh", 0.85, 0.85, 0.85, 1.33);
```

Ports : `in1` (flux moteur / *motive*), `in2` (flux aspiré / *suction*), `out1` (refoulement / *discharge*).
